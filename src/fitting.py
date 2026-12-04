import pandas as pd
import numpy as np
import StressTools as tools
import curves.fitCurves as fit
import curves.bezier as bezier
import utils
import backend
from scipy import stats
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans


def find_heading(points: pd.DataFrame, reverse: bool = False) -> np.array:
    """
    Finds the heading in degrees at a particular point on a cycloid. Degrees are measured as the max of the clockwise
    or counter-clockwise distance so the value is always >= 180.
    :type points: DataFrame
    :param points:
    :type reverse: boolean
    :param reverse: When True indicates that the point headings are measured from the last element to the first
    :return: Array of degree heading values
    """
    if reverse:
        origin = 1
        destination = 0
    else:
        origin = 0
        destination = 1

    rise = points[destination][1] - points[origin][1]  # lats
    run = points[destination][0] - points[origin][0]  # longitudes

    degrees = np.degrees(np.arctan2(run, rise))
    if degrees < 0:
        degrees += 360
    return degrees if degrees > 180 else degrees + 180


def fit_arc(arc: pd.DataFrame, max_error: float = 0.05, reverse: bool = False, starting_point: int = 1,
            tolerance: float = 1, output_points: int = 100) -> pd.DataFrame:
    """
    Creates a bezier curve interpolation of a single cycloid arc.

    :type output_points: int
    :type tolerance: float
    :type starting_point: int
    :type reverse: bool
    :type max_error: float
    :type arc: DataFrame

    :param arc: The set of points representing the lat/lon measurements of the cycloid arc
    :param max_error: The maximum distance from an actual lat/lon point that the equivalent interpolated point
    on the bezier curve is allowed to have.
    :param reverse: When true, arrange the bezier control points from last point in arc to first.
    :param starting_point: The starting point number to use in the output. Useful in a loop where we're combining the
    output from several calls to fit_arc.
    :param tolerance: Rounding size for rounded heading values
    :param output_points: The number evenly-spaced, interpolated points along the bezier curve to include in the output
    value
    :return: DataFrame of interpolated points for the arc
    """
    points = np.array(arc)
    controls = fit.fitCurve(points, max_error)

    if reverse:
        controls = controls[::-1]

    rows = []
    point_number = starting_point
    for control in controls:
        if reverse:
            control.reverse()
        for time in np.arange(0, 1, 1 / output_points):
            point = bezier.q(control, time)

            heading = find_heading(bezier.find_cubic_r_points(control, time))
            rows.append({
                'pointNumber': point_number,
                'lon': point[0],
                'lat': point[1],
                'heading': heading,
                'headingCategory': utils.round_heading(heading, tolerance),
                'isCusp': False
            })
            point_number += 1

    if len(rows) > 0:
        rows[0]['isCusp'] = True
        rows[-1]['isCusp'] = True

    return pd.DataFrame(rows)


def create_cycloid_bezier(arcs: list, points_per_curve: int = 100, max_error: float = 0.05) -> pd.DataFrame:
    """
    Creates an interpolated bezier curve representation of a cycloid with evenly-spaced points. Runs in the Rust
    extension unless the Python backend is selected (see backend.py). The parameters and the result are those of
    create_cycloid_bezier_py.
    """
    if backend.use_rust():
        import rust_backend
        return rust_backend.create_cycloid_bezier(arcs, points_per_curve=points_per_curve, max_error=max_error)

    return create_cycloid_bezier_py(arcs, points_per_curve=points_per_curve, max_error=max_error)


def create_cycloid_bezier_py(arcs: list, points_per_curve: int = 100, max_error: float = 0.05) -> pd.DataFrame:
    """
    Python reference implementation of create_cycloid_bezier.

    Creates an interpolated bezier curve representation of a cycloid with evenly-spaced points.  Each arc is represented
    as its own independent bezier curve.

    :type max_error: float
    :type points_per_curve: int
    :type arcs: list of DataFrames

    :param arcs: List of each arc in the cycloid. Each arc should be a DataFrame with a 'lat' and 'lon' column
    :param points_per_curve: The number of points to output per cycloid arc
    :param max_error: The maximum distance from an actual lat/lon point that the equivalent interpolated point
    on the bezier curve is allowed to have.
    :return: DataFrame of interpolated points for the cycloid
    """
    all_curves = None

    for index, arc in enumerate(arcs):
        starting_point = all_curves.shape[0] + 1 if all_curves is not None else 1
        curve = fit_arc(arc,
                        starting_point=starting_point,
                        output_points=points_per_curve,
                        max_error=max_error)
        curve['arcNumber'] = index + 1
        all_curves = curve if all_curves is None else pd.concat([all_curves, curve], ignore_index=True)

    return all_curves


def match_orientations(curve: pd.DataFrame, stresses: pd.DataFrame, positive_only: bool = True) -> pd.DataFrame:
    """
    Merges a stress field with a set of lat/lon locations along a curve. The stress field data includes magnitude and
    direction. If there are multiple matches, the one with the highest stress is used.

    :type positive_only: bool
    :type stresses: DataFrame
    :type curve: DataFrame
    :rtype: DataFrame

    :param curve: DataFrame of lat/lon points representing the cycloid points to match
    :param stresses: DataFrame of stress field at points that align with the points in curve
    :param positive_only: When true, only matches stress field points with a positive stress
    :return: Merged DataFrame with the stress field values that align by lat/lon to the points in curve.
    """
    merged = curve.merge(
        stresses,
        how='left',
        on=['lon', 'lat', 'headingCategory']
    )

    if positive_only:
        merged = merged.loc[merged['stress'] > 0]

    merged['maxStress'] = merged.groupby('pointNumber')['stress'].transform('max')
    merged_unique = merged.loc[merged['stress'] == merged['maxStress']]

    return merged_unique


def calculate_loss(frame, point_count=100):
    if len(frame) == 0:
        return point_count

    diffs = np.diff(frame.sort_values('pointNumber')['pointNumber'])

    edges = frame.iloc[[0, -1]]
    start_diff = edges.iloc[0].pointNumber - 1
    end_diff = 100 - edges.iloc[1].pointNumber

    diffs = np.append(diffs, [start_diff, end_diff])
    return max(diffs)


def test_arc(
            arc,
            phase_increment,
            interior,
            eccentricity,
            obliquity,
            nsr,
            steps=360, positive_only=True):
    results = []
    points = len(arc)

    for phase in range(0, 361, phase_increment):
        field = tools.get_simon_stress_field(
            interior,
            arc,
            phase,
            eccentricity,
            obliquity,
            nsr,
            steps=steps)
        matches = match_orientations(arc, field, positive_only)
        loss = calculate_loss(matches, points)

        results.append({
            'phase': phase,
            'error': loss
        })
        print(f'Calculated for phase {phase}')

    return pd.DataFrame(results)


def find_heading_error(curve: pd.DataFrame, stresses: pd.DataFrame, positive_only: bool = True) -> pd.DataFrame:
    """
    Merges a cycloid's points with a stress field and calculates heuristics on well the observed data matches the
    calculated stress field, such as orientation alignment and stress magnitudes.

    :type positive_only: boolean
    :type stresses: DataFrame
    :type curve: DataFrame
    :rtype: DataFrame

    :param curve: Frame of lat/lon locations of points along a cycloid
    :param stresses: Frame of stress field at points that match points in curve
    :param positive_only: When True only stress field values with a positive stress are considered
    :return: Merged DataFrame that includes information on how well the stress field matches observed data.
    """
    find_stress_level_of_total(stresses)

    data = stresses.loc[stresses['stress'] > 0] if positive_only else stresses
    # data = data.loc[data['stress'] > 35]
    merged = curve.merge(
        data,
        how='left',
        on=['lat', 'lon']
    )
    # Headings are fracture orientations, so they repeat every 180 degrees (181 and 359 are 2 degrees apart)
    heading_diff = np.abs(merged['heading_x'] - merged['heading_y']) % 180
    merged['deltaHeading'] = np.minimum(heading_diff, 180 - heading_diff)
    merged['minDeltaHeading'] = merged.groupby('pointNumber')['deltaHeading'].transform('min')
    merged['maxStress'] = merged.groupby('pointNumber')['stress'].transform('max')

    merged_unique = merged.loc[(merged['deltaHeading'] == merged['minDeltaHeading'])].copy()
    merged_unique['maxStress'] = merged_unique.groupby('pointNumber')['stress'].transform('max')

    merged_unique = merged_unique.loc[merged_unique['stress'] == merged_unique['maxStress']]

    return merged_unique[['pointNumber', 'lon', 'lat', 'time', 'heading_x',
                          'heading_y', 'stress', 'deltaHeading', 'isCusp', 'arcNumber',
                          'deltaStress', 'overallMaxStress', 'stressPctOfMax']]


def find_stress_level_of_total(field: pd.DataFrame) -> None:
    """
    Calculates max stress at each lat/lon and % of max stress for time step in the stress field. The results
    are added as columns to the field parameter.

    :type field: DataFrame
    :param field: The stress field
    """
    groups = field.groupby(['lon', 'lat'])['stress']
    field['overallMaxStress'] = groups.transform('max')
    field['stressPctOfMax'] = field['stress'] / field['overallMaxStress']


def normalize_parameters(params: np.array) -> np.array:
    """
    Normalizes parameter values for stress field calculations for use in an optimization algorithm

    :type params: Numpy Array
    :param params: array of parameter values
    :return: normalized parameter values
    """
    min_vals = np.array([0, 0.1, 0])
    max_vals = np.array([360, 1, 360])

    if len(params) == 3:
        variables = (params - min_vals) / (max_vals - min_vals)
    else:
        variables = (params - min_vals[0:2:]) / (max_vals[0:2:] - min_vals[0:2:])

    return variables


def calc_non_monotonic_error_rate(series: pd.Series) -> float:
    """
    Calculates how close to monotonic the values in a data series are. Checks both forward and reverse.

    :param series: Data series to evaluate.
    :return: monotonic error ratio. 0.0 if perfectly monotonic, 1.0 if completely not monotonic
    """
    if series.shape[0] == 0:
        return

    forward_error = 0
    reverse_error = 0
    prev_value = None

    for row in series:
        if prev_value is None:
            pass
        elif row > prev_value:
            reverse_error += 1
        elif row < prev_value:
            forward_error += 1
        else:  # equal values
            pass

        prev_value = row

    error = min([forward_error, reverse_error])
    error_rate = error / series.shape[0]

    return error_rate


def get_time_error_coefficient(data: pd.DataFrame) -> float:
    """
    Calculates an error coefficient for use in gradient calculation in minimization. The error is based on how
    monotonic the time data is in relation to the points (more monotonic = less error).  Forward and reverse are both
    checked.

    :param data: DataFrame with pointNumber and time columns to test
    :return: Value between 1 and 2 where 1 is perfectly monotonic time data.
    """
    time_df = data.copy().sort_values('pointNumber')

    mask = time_df.time < 180
    time_df.loc[mask, 'time'] = time_df.loc[mask, 'time'] + 360

    error_rate = calc_non_monotonic_error_rate(time_df.time)
    return 1 + error_rate


def get_stress_error_coefficient(data: pd.DataFrame) -> float:
    """
    Calculates an error coefficient for use in gradient calculation in minimization. The error is based on how
    monotonic the stress data is in relation to the cusps in a cycloid (more monotonic = less error).  Forward and
    reverse are both checked.

    :param data: DataFrame of points that represent the cusps of a cycloid which contain pointNumber, arcNumber and
    stress columns.
    :return: Value between 1 and 2 where 1 is perfectly monotonic stress data
    """
    cusps = data.copy()

    # forward
    starts = cusps.sort_values('pointNumber', ascending=True).drop_duplicates(['arcNumber'])
    forward_error_rate = calc_non_monotonic_error_rate(starts.stress)

    # reverse
    starts = cusps.sort_values('pointNumber', ascending=False).drop_duplicates(['arcNumber'])
    reverse_error_rate = calc_non_monotonic_error_rate(starts.stress)

    return 1 + min([forward_error_rate, reverse_error_rate])


def calc_monotonic_errors(data, dataset):
    error = get_stress_error_coefficient(dataset)
    data['stressError'] = error

    error = data.groupby('arcNumber').apply(get_time_error_coefficient)
    data['timeError'] = data['arcNumber'].map(error)

    return data


# Step (in normalized parameter units) used for the central-difference gradient in test_stress_parameters. The loss
# surface is jagged at small scales because stress headings are sampled at discrete time steps, so the step needs to
# be large enough to average over that.
GRADIENT_STEP = 0.02


def calc_stress_parameter_errors(batch, dataset, params, interior):
    """
    Calculates the per-point error for a set of normalized stress parameters. Runs in the Rust extension unless the
    Python backend is selected (see backend.py). See test_stress_parameters for a description of the parameters.

    :return: tuple with the loss value (root mean squared error, which does not depend on the number of points) and
    the array of per-point errors
    """
    if backend.use_rust():
        import rust_backend
        return rust_backend.calc_stress_parameter_errors(batch, dataset, params, interior)

    return calc_stress_parameter_errors_py(batch, dataset, params, interior)


# noinspection DuplicatedCode
def calc_stress_parameter_errors_py(batch, dataset, params, interior):
    """
    Python reference implementation of calc_stress_parameter_errors.

    Calculates the per-point error for a set of normalized stress parameters. See test_stress_parameters for a
    description of the parameters.

    :return: tuple with the loss value (root mean squared error, which does not depend on the number of points) and
    the array of per-point errors
    """
    min_vals = np.array([0, 0.1, 0])
    max_vals = np.array([360, 1, 360])

    if len(params) == 3:
        variables = params * (max_vals - min_vals) + min_vals  # denormalize
        phase, obliquity, longitude = variables
    else:
        variables = params * (max_vals[0:2:] - min_vals[0:2:]) + min_vals[0:2:]
        phase, obliquity = variables
        longitude = 0

    test_data = batch.copy()
    test_data['lon'] = test_data['lon'] + longitude

    field = tools.build_simon_stress_field_py(
        interior,
        test_data,
        phase_degrees=phase,
        eccentricity=0.01,
        obliquity_radians=np.radians(obliquity),
        nsr_radians=0,
        is_async=True,
        steps=360)

    cusps = dataset.loc[dataset['isCusp']]
    cusp_field = tools.build_simon_stress_field_py(
        interior,
        cusps,
        phase_degrees=phase,
        eccentricity=0.01,
        obliquity_radians=np.radians(obliquity),
        nsr_radians=0,
        is_async=True,
        steps=360)

    cusp_error = find_heading_error(cusps.copy(), cusp_field, positive_only=False)
    error = find_heading_error(test_data, field)
    error = calc_monotonic_errors(error, cusp_error)

    result = error['deltaHeading'] * (1 + (1 - error['stressPctOfMax'])) * error['stressError'] * error['timeError']
    error_array = np.array(result)

    root_mean_squared_error = np.sqrt(np.mean(np.power(result, 2)))

    return root_mean_squared_error, error_array


def test_stress_parameters(batch, dataset, params, param_diff, previous_error, interior):
    """
    Objective function to be used with the Adam minimization algorithm. The loss value is based on how well the stress
    field directions and magnitudes align with the shape of the cycloid represented in the dataset.

    The gradient is a central finite difference of the loss: each parameter is stepped up and down by GRADIENT_STEP
    and the loss is re-evaluated on the same batch, so the difference reflects only the parameter change. This costs
    two extra stress field evaluations per parameter.

    Runs in the Rust extension unless the Python backend is selected (see backend.py).

    :type batch: DataFrame
    :param batch: Random sampling of a subset of cycloid points that will be used to calculate loss for a single
    iteration of optimization

    :type dataset: DataFrame
    :param dataset: The full dataset of cycloid points. It is used to find the cycloid cusps and include consistency
    moving across cusps in stress magnitude as an input into the loss calculation.

    :type params: Array
    :param params: The list of normalized parameter values to be used in stress field calculations. If 3 parameters are
    provided they are phase, obliquity, and longitude in that order.  If 2 are provided, longitude is omitted.

    :type param_diff: Array
    :param param_diff: Unused. Kept so the signature matches what Adam.minimize passes to an objective function.

    :type previous_error: Array
    :param previous_error: Unused. Kept so the signature matches what Adam.minimize passes to an objective function.

    :type interior: Interior
    :param interior: SIMON interior structure used to calculate tidal stress values

    :return: tuple with the loss, the loss gradient with respect to each parameter, and the array of per-point errors
    """
    if backend.use_rust():
        import rust_backend
        return rust_backend.test_stress_parameters(batch, dataset, params, interior, GRADIENT_STEP)

    return test_stress_parameters_py(batch, dataset, params, param_diff, previous_error, interior)


def test_stress_parameters_py(batch, dataset, params, param_diff, previous_error, interior):
    """
    Python reference implementation of test_stress_parameters.
    """
    params = np.array(params, dtype=float)
    loss, error_array = calc_stress_parameter_errors_py(batch, dataset, params, interior)

    gradient = np.zeros_like(params)
    for index in range(len(params)):
        step = np.zeros_like(params)
        step[index] = GRADIENT_STEP

        loss_up, _ = calc_stress_parameter_errors_py(batch, dataset, params + step, interior)
        loss_down, _ = calc_stress_parameter_errors_py(batch, dataset, params - step, interior)
        gradient[index] = (loss_up - loss_down) / (2 * GRADIENT_STEP)

    # A side with no matched points gives a NaN loss; treat that parameter as having no usable slope this iteration
    gradient = np.nan_to_num(gradient, nan=0.0, posinf=0.0, neginf=0.0)

    return loss, gradient, error_array


def calc_full_curve_loss(dataset, params, interior):
    """
    Loss for a set of normalized parameters measured on every point in the dataset rather than a random batch.

    :param dataset: The full dataset of cycloid points
    :param params: Normalized parameter values (phase, obliquity and optionally longitude)
    :param interior: SIMON interior structure used to calculate tidal stress values
    :return: root mean squared error across all points in the dataset
    """
    loss, _ = calc_stress_parameter_errors(dataset, dataset, np.array(params, dtype=float), interior)
    return loss


def rank_fits_on_full_curve(history, dataset, interior, candidates=25, min_separation=0.01):
    """
    Re-ranks optimizer iterations by their loss on the full dataset. The loss recorded during optimization comes from
    a small random batch, so the lowest values partly reflect which points were drawn. The iterations with the lowest
    batch losses are used as candidates and each one is re-scored on the full dataset.

    :param history: Optimizer history, an array (or DataFrame) with loss in the first column followed by the
    normalized parameters
    :param dataset: The full dataset of cycloid points
    :param interior: SIMON interior structure used to calculate tidal stress values
    :param candidates: Number of candidate iterations to re-score
    :param min_separation: Candidates closer than this (in normalized units, in every parameter) to one already
    selected are skipped so the same fit is not scored repeatedly
    :return: array with the same columns as history for the candidates, where loss is the full dataset loss, sorted
    from lowest to highest loss
    """
    if backend.use_rust():
        import rust_backend
        return rust_backend.rank_fits(history, dataset, interior, candidates=candidates,
                                      min_separation=min_separation)

    return rank_fits_on_full_curve_py(history, dataset, interior, candidates=candidates,
                                      min_separation=min_separation)


def rank_fits_on_full_curve_py(history, dataset, interior, candidates=25, min_separation=0.01):
    """
    Python reference implementation of rank_fits_on_full_curve.
    """
    rows = np.array(history, dtype=float)
    rows = rows[~np.isnan(rows[:, 0])]
    rows = rows[np.argsort(rows[:, 0])]

    selected = []
    for row in rows:
        if len(selected) >= candidates:
            break
        if all(np.max(np.abs(row[1:] - other[1:])) >= min_separation for other in selected):
            selected.append(row)

    scored = np.array([[calc_full_curve_loss(dataset, row[1:], interior), *row[1:]] for row in selected])
    scored = scored[~np.isnan(scored[:, 0])]

    return scored[np.argsort(scored[:, 0])]


def get_arc_distance(lon_series, lat_series, radius, reverse=False):
    if reverse:
        lons = np.radians(lon_series[::-1])
        lats = np.radians(lat_series[::-1])
    else:
        lons = np.radians(lon_series)
        lats = np.radians(lat_series)
    lons_prev = np.roll(lons, 1)
    lons_prev[0] = lons_prev[1]

    lats_prev = np.roll(lats, 1)
    lats_prev[0] = lats_prev[1]

    c1 = (np.sin((lats - lats_prev) / 2)) ** 2
    c2 = (np.sin((lons - lons_prev) / 2)) ** 2

    distance = 2 * radius * np.arcsin(np.sqrt(c1 + np.cos(lats) * np.cos(lats_prev) * c2))

    if reverse:
        return distance[::-1]
    else:
        return distance


def calc_k_stress(stresses, lengths):
    return (1.12 * stresses * 1000 *
            np.sqrt(np.pi * lengths * 1000)) / 1000


def calc_change_rate(x, y):
    dx = np.diff(x)
    dy = np.diff(y)
    changes = np.insert(np.abs(dy / dx), 0, 0)

    return changes


def add_metrics(stress, interior):
    radius_km = interior.radius / 1000
    stress['segLengthKm'] = get_arc_distance(stress['lon'], stress['lat'], radius_km)
    stress['segLengthKmReverse'] = get_arc_distance(stress['lon'], stress['lat'], radius_km, reverse=True)

    stress['cumulativeCycloidLength'] = np.cumsum(stress['segLengthKm'])
    stress['cumulativeCycloidLengthReverse'] = (np.cumsum(stress[::-1]['segLengthKmReverse']))[::-1]

    stress['cumulativeArcLength'] = stress.groupby('arcNumber')['segLengthKm'].cumsum()
    stress['cumulativeArcLengthReverse'] = stress[::-1].groupby('arcNumber')['segLengthKmReverse'].cumsum()[::-1]

    stress['KStress'] = calc_k_stress(stress['stress'], stress['cumulativeArcLength'])
    stress['KStressReverse'] = calc_k_stress(stress['stress'], stress['cumulativeArcLengthReverse'])
    stress['headingChangeRate'] = calc_change_rate(stress['lon'], stress['heading_x'])
    stress['headingAcceleration'] = calc_change_rate(stress['lon'], stress['headingChangeRate'])

    return stress


def match_stresses(batch, params, interior, save_stress_field=False, path='./output/stressfield.csv.gz'):
    """
    Matches every point of a curve against the stress field for a set of parameters and adds the fit metrics. Runs in
    the Rust extension unless the Python backend is selected (see backend.py).

    :param batch: DataFrame of cycloid points to match
    :param params: phase and obliquity in degrees, optionally followed by a longitude offset in degrees
    :param interior: SIMON interior structure used to calculate tidal stress values
    :param save_stress_field: When True the full stress field is written to path as a gzipped CSV
    :param path: Where to write the stress field
    :return: tuple with the DataFrame of matched points and the root mean squared error
    """
    if backend.use_rust():
        import rust_backend
        return rust_backend.match_stresses(batch, params, interior, save_stress_field=save_stress_field, path=path)

    return match_stresses_py(batch, params, interior, save_stress_field=save_stress_field, path=path)


# noinspection DuplicatedCode
def match_stresses_py(batch, params, interior, save_stress_field=False, path='./output/stressfield.csv.gz'):
    """
    Python reference implementation of match_stresses.
    """
    if len(params) == 3:
        phase, obliquity, longitude = params
    else:
        phase, obliquity = params
        longitude = 0

    test_data = batch.copy()
    test_data['lon'] = test_data['lon'] + longitude

    field = tools._get_simon_stress_field_py(
        interior,
        test_data,
        phase_degrees=phase,
        eccentricity=0.01,
        obliquity_radians=np.radians(obliquity),
        nsr_radians=0,
        is_async=True,
        steps=360)

    cusps = test_data.loc[test_data['isCusp']]
    cusp_field = tools.build_simon_stress_field_py(
        interior,
        cusps,
        phase_degrees=phase,
        eccentricity=0.01,
        obliquity_radians=np.radians(obliquity),
        nsr_radians=0,
        is_async=True,
        steps=360)

    cusp_error = find_heading_error(cusps.copy(), cusp_field, positive_only=False)
    error = find_heading_error(test_data, field)
    error = calc_monotonic_errors(error, cusp_error)
    error = add_metrics(error, interior)

    result = error['deltaHeading'] * (1 + (1 - error['stressPctOfMax'])) * error['stressError'] * error['timeError']

    root_mean_squared_error = np.sqrt(np.mean(np.power(result, 2)))

    if save_stress_field:
        field.to_csv(path, index=False, compression='gzip')

    return error, root_mean_squared_error


# noinspection PyUnresolvedReferences
class Adam:

    def __init__(self, alpha=1e-3, beta1=0.9, beta2=0.999, epsilon=1e-8, decay=0.0):
        """
        :param alpha: Initial step size
        :param beta1: Decay rate for the first moment estimate
        :param beta2: Decay rate for the second moment estimate
        :param epsilon: Small value to avoid division by zero
        :param decay: Step size decay rate. The step size at iteration t is alpha / sqrt(1 + decay * t), so 0 keeps
        the step size constant. A decaying step size is needed for the parameters to settle when the loss is noisy.
        """
        self.alpha = alpha
        self.decay = decay
        self.beta1 = beta1
        self.beta2 = beta2
        self.epsilon = epsilon

    @staticmethod
    def adjust_parameters(params, constraints):
        for index in range(len(params)):
            constraint = constraints[index]
            min_value = constraint.get('minValue')
            max_value = constraint.get('maxValue')
            wrap_value = constraint.get('wrapValue')
            unstick = constraint.get('unstick')

            if wrap_value and min_value is not None and max_value is not None:
                if params[index] > max_value:
                    params[index] = min_value + (params[index] - max_value)
                elif params[index] < min_value:
                    params[index] = max_value - (min_value - params[index])
            elif unstick and min_value is not None and max_value is not None:
                if params[index] > max_value or params[index] < min_value:
                    params[index] = np.random.rand() * (max_value - min_value) + min_value
            elif max_value is not None and params[index] > max_value:
                params[index] = max_value
            elif min_value is not None and params[index] < min_value:
                params[index] = min_value

        return params

    def minimize(
                self,
                objective_function,
                dataset,
                starting_params,
                interior,
                constraints=[{}, {}, {}],
                batch_size=32,
                threshold=0.01,
                max_iterations=10000,
                verbose=False,
                info_frequency=150,
                patience=200,
                loss_window=50,
                min_improvement=0.01,
                full_loss_function=None,
                rescore_count=10,
                seed=None,
                batch_indices=None):
        """
        Attempts to find a set of parameters that provides the minimum loss based on an objective function against a
        data set.

        The whole loop runs in the Rust extension when the Rust backend is selected (see backend.py),
        objective_function is test_stress_parameters and full_loss_function is None or calc_full_curve_loss. Progress
        lines are then printed when the fit has finished rather than while it runs. Any other objective or full loss
        function runs the Python loop.

        :param objective_function: function that can accept a data sample and calculate a loss value, error gradient,
               and error vector.  The signature is function(data_sample, full_dataset, parameters, delta_parameters,
               previous_error_vector, interior_structure)
        :param dataset: The data to sample and use in the objective function to calculate loss
        :param starting_params: array-like starting values to use for the parameters into the loss function
        :param interior: Interior structure object for SIMON stress calculations
        :param constraints: array-like list of constraint dictionaries which can specify min/max values, and how
               boundary situations are handled.
        :param batch_size: Number of rows sampled from the dataset for each iteration
        :param threshold: Target loss for minimization, looping will stop when loss reaches the threshold. The loss
               from a small batch rarely gets this low, so patience is normally what stops the loop.
        :param max_iterations: Stopping point for minimization attempts if threshold is not reached
        :param verbose: When True stats will be output for every 25 iterations, when false the output will be
               dictated by info_frequency
        :param info_frequency: When verbose is False info_frequency sets how frequently minimization output will be
               printed.
        :param patience: Stops the loop when the average loss over the last loss_window iterations has not improved
               by at least min_improvement (as a fraction) for this many iterations. None disables this check.
        :param loss_window: Number of iterations averaged when checking for improvement
        :param min_improvement: Fractional drop in the averaged loss that counts as an improvement
        :param full_loss_function: Optional function(dataset, parameters, interior_structure) that returns the loss on
               the whole dataset. When provided, the best case is chosen by re-scoring the rescore_count iterations
               with the lowest batch losses (plus the final iteration) on the whole dataset. Without it the best case
               is the lowest single-batch loss, which favours batches that happened to draw easy points.
        :param rescore_count: Number of iterations re-scored when full_loss_function is provided
        :param seed: Optional seed for drawing batches, to make a fit repeatable. Without it batches follow numpy's
               global random state. The two backends draw different batches for the same seed.
        :param batch_indices: Optional array with one row of dataset row positions per iteration, used as the batches
               instead of random draws (batch_size is then ignored). Meant for comparing runs step by step.
        :return: tuple which includes the history of loss values, the best-case lowest loss with parameters used,
                 the loss and params used for the last iteration, and a full history of losses and parameters used
        """
        if self._runs_in_rust(objective_function, full_loss_function, threshold, max_iterations, loss_window,
                              rescore_count):
            import rust_backend
            result = rust_backend.adam_minimize(
                self, dataset, starting_params, interior, constraints, batch_size, threshold, max_iterations,
                patience, loss_window, min_improvement, None if full_loss_function is None else rescore_count,
                GRADIENT_STEP, seed=seed, batch_indices=batch_indices)
            self._print_progress(result[3], max_iterations, verbose, info_frequency)

            return result

        return self._minimize_py(
            objective_function, dataset, starting_params, interior, constraints=constraints, batch_size=batch_size,
            threshold=threshold, max_iterations=max_iterations, verbose=verbose, info_frequency=info_frequency,
            patience=patience, loss_window=loss_window, min_improvement=min_improvement,
            full_loss_function=full_loss_function, rescore_count=rescore_count, seed=seed,
            batch_indices=batch_indices)

    @staticmethod
    def _runs_in_rust(objective_function, full_loss_function, threshold, max_iterations, loss_window, rescore_count):
        if not backend.use_rust():
            return False
        if objective_function is not test_stress_parameters:
            return False
        if full_loss_function is not None and full_loss_function is not calc_full_curve_loss:
            return False

        # Runs that never iterate, and the None and negative slice arguments Python allows, are left to the Python loop
        if loss_window is None or rescore_count is None:
            return False

        return max_iterations >= 1 and threshold < 100 and loss_window >= 0 and rescore_count >= 0

    @staticmethod
    def _print_progress(history, max_iterations, verbose, info_frequency):
        """
        Prints the lines the Python loop prints while it runs, from the history of a finished fit.
        """
        losses = history[:, 0]
        window_size = 25
        for time in range(1, len(history) + 1):
            if verbose or time % info_frequency == 0:
                avg_loss = np.average(losses[max(time - window_size, 0):time])
                print(f'Iteration {time}/{max_iterations} -- Loss Output: {losses[time - 1]} -- '
                      f'Moving Avg Loss: {avg_loss}')
                print(f'\tParameters used: {history[time - 1, 1:]}')

    def _minimize_py(
                self,
                objective_function,
                dataset,
                starting_params,
                interior,
                constraints=[{}, {}, {}],
                batch_size=32,
                threshold=0.01,
                max_iterations=10000,
                verbose=False,
                info_frequency=150,
                patience=200,
                loss_window=50,
                min_improvement=0.01,
                full_loss_function=None,
                rescore_count=10,
                seed=None,
                batch_indices=None):
        """
        Python reference implementation of minimize.
        """
        sampler = None if seed is None else np.random.RandomState(seed)

        params = np.array(starting_params, dtype=float)
        old_params = np.zeros_like(params)
        previous_error_vector = np.random.randn(batch_size)

        best_case = dict(loss=np.inf, parameters=params)
        losses = []
        history = []

        moment = [np.zeros_like(params)]
        raw_moment = [np.zeros_like(params)]

        best_average_loss = np.inf
        stale_iterations = 0

        loss = 100
        time = 1
        while loss > threshold and time < max_iterations + 1:
            if batch_indices is not None:
                batch = dataset.iloc[batch_indices[time - 1]]
            else:
                batch = dataset.sample(batch_size, random_state=sampler)

            delta_params = params - old_params
            loss, gradient, previous_error_vector = objective_function(batch, dataset, params, delta_params,
                                                                       previous_error_vector, interior)
            history.append(np.array([loss, *params]))

            losses.append(loss)
            if loss < best_case['loss']:
                best_case['loss'] = loss
                best_case['parameters'] = params

            moment.append(self.beta1 * moment[time - 1] + (1. - self.beta1) * gradient)
            raw_moment.append(self.beta2 * raw_moment[time - 1] + (1. - self.beta2) * gradient ** 2)

            alpha = self.alpha / np.sqrt(1. + self.decay * time)
            learning_rate = alpha * (np.sqrt(1. - self.beta2 ** time) / (1. - self.beta1 ** time))

            old_params = params
            params = params - learning_rate * moment[time] / (np.sqrt(raw_moment[time]) + self.epsilon)

            params = self.adjust_parameters(params, constraints)

            if verbose:
                window_size = 25
                avg_loss = np.average(losses) if len(losses) < window_size else np.average(losses[-1 * window_size:])
                print(f'Iteration {time}/{max_iterations} -- Loss Output: {loss} -- Moving Avg Loss: {avg_loss}')
                print(f'\tParameters used: {old_params}')
            elif time % info_frequency == 0:
                window_size = 25
                avg_loss = np.average(losses) if len(losses) < window_size else np.average(losses[-1 * window_size:])
                print(f'Iteration {time}/{max_iterations} -- Loss Output: {loss} -- Moving Avg Loss: {avg_loss}')
                print(f'\tParameters used: {old_params}')

            time += 1

            if patience is not None and len(losses) >= loss_window:
                average_loss = np.nanmean(losses[-loss_window:])
                if average_loss < best_average_loss * (1. - min_improvement):
                    best_average_loss = average_loss
                    stale_iterations = 0
                else:
                    stale_iterations += 1

                if stale_iterations >= patience:
                    break

        history = np.array(history)

        if full_loss_function is not None:
            candidates = history[np.argsort(history[:, 0])][:rescore_count]
            candidates = np.vstack([candidates, history[-1]])
            for candidate in candidates:
                full_loss = full_loss_function(dataset, candidate[1:], interior)
                if not np.isnan(full_loss) and (best_case.get('batchLoss') is None or full_loss < best_case['loss']):
                    best_case = dict(loss=full_loss, parameters=candidate[1:], batchLoss=candidate[0])

        return np.array(losses), best_case, dict(loss=loss, parameters=old_params), history


# noinspection DuplicatedCode
def optimization_heat_map(optimize_output, cycloid_name):
    phase = optimize_output[3].T[1]
    obliquity = optimize_output[3].T[2]
    loss = optimize_output[3].T[0]

    phase_min = phase.min()
    obl_min = obliquity.min()
    loss_min = loss.min()
    phase_max = phase.max()
    obl_max = obliquity.max()
    loss_max = loss.max()

    # First Obliquity vs loss
    dataset = np.vstack([obliquity, loss])
    x, y = np.mgrid[obl_min:obl_max:100j, loss_min:loss_max:100j]
    positions = np.vstack([x.ravel(), y.ravel()])
    kernel = stats.gaussian_kde(dataset)
    z = np.reshape(kernel(positions).T, x.shape)

    plt.figure(figsize=(10, 5))
    plt.imshow(z.transpose(),
               origin="lower",
               extent=[obl_min, obl_max, loss_min, loss_max],
               aspect=(obl_max - obl_min) / (loss_max - loss_min))
    plt.ylim(ymin=loss_min, ymax=min([5, loss_max]))
    plt.title(f'{cycloid_name} - Obliquity Concentration')
    plt.xlabel('Obliquity')
    plt.ylabel('Loss')

    # Then do Phase vs loss
    dataset = np.vstack([phase, loss])
    kernel = stats.gaussian_kde(dataset)
    x, y = np.mgrid[phase_min:phase_max:100j, loss_min:loss_max:100j]
    z = np.reshape(kernel(positions).T, x.shape)

    plt.figure(figsize=(10, 5))
    plt.imshow(z.transpose(),
               origin="lower",
               extent=[phase_min, phase_max, loss_min, loss_max],
               aspect=(phase_max - phase_min) / (loss_max - loss_min))
    plt.ylim(ymin=loss_min, ymax=min([5, loss_max]))
    plt.title(f'{cycloid_name} - Phase Concentration')
    plt.xlabel('Phase')
    plt.ylabel('Loss')


def find_best_parameters_from_frame(optimize_history):
    df = optimize_history.loc[optimize_history['loss'] < 1]

    # Find loss threshold
    loss_hist = np.histogram(df['loss'], bins=100, density=True)
    index = np.argmax(loss_hist[0])
    threshold = loss_hist[1][index + 1]

    # find param values
    best_fits = df.loc[df['loss'] <= threshold]
    if len(best_fits < 2):
        best_fits = optimize_history.sort_values('loss').head(5)

    param_hist = np.histogram2d(best_fits['phase'], best_fits['obliquity'], bins=50, density=True)
    index = np.unravel_index(np.argmax(param_hist[0]), param_hist[0].shape)
    phase = np.average(param_hist[1][index[0]:index[0] + 2])
    obliquity = np.average(param_hist[2][index[1]:index[1] + 2])

    return phase, obliquity


def find_best_parameters_from_frame_new(optimize_history, include_longitude=False):
    param_list = ['phase', 'obliquity', 'longitude'] if include_longitude else ['phase', 'obliquity']

    # Filter by low loss
    threshold = optimize_history['loss'].quantile(0.10)
    best_fits = optimize_history.loc[optimize_history['loss'] <= threshold]
    num_fits = len(best_fits)

    if num_fits <= 5:
        best_fits = optimize_history.sort_values('loss').head(5)

    # Find cluster count
    if num_fits < 20:
        num_clusters = 2
    else:
        num_clusters = num_fits // 10

    # Applying K-Means clustering
    clusters = KMeans(n_clusters=num_clusters, n_init='auto').fit(best_fits[param_list])

    # Finding the cluster with the highest frequency
    labels, counts = np.unique(clusters.labels_, return_counts=True)
    most_common_cluster = labels[np.argmax(counts)]

    # Calculating the centroid of the most common cluster
    if include_longitude:
        phase, obliquity, longitude = clusters.cluster_centers_[most_common_cluster]
        return phase, obliquity, longitude
    else:
        phase, obliquity = clusters.cluster_centers_[most_common_cluster]
        return phase, obliquity


def find_best_parameters(optimize_output):
    shape = optimize_output[3].shape
    if shape[1] == 3:
        df = pd.DataFrame(optimize_output[3], columns=['loss', 'phase', 'obliquity'])
        include_longitude = False
    else:
        df = pd.DataFrame(optimize_output[3], columns=['loss', 'phase', 'obliquity', 'longitude'])
        include_longitude = True

    return find_best_parameters_from_frame_new(df, include_longitude)
