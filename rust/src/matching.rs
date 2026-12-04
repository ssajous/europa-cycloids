//! Matching a cycloid's observed headings against the tidal stress field, and the loss built on that match.
//!
//! This is the Rust version of `fitting.find_heading_error`, `fitting.calc_monotonic_errors` and
//! `fitting.calc_stress_parameter_errors`. For every point the time step whose stress heading is closest to the
//! observed heading is selected (the highest stress wins a tie), the heading difference is weighted by how far the
//! stress is below its daily maximum and by two monotonicity coefficients, and the loss is the RMS of the result.
//!
//! Instead of building a table of every point and time step and joining it to the curve, each point is scanned once.
//! The scan does not need a heading per step: the folded heading difference δ between the observed heading and the
//! stress heading satisfies `cos 2δ = (2τ·sin 2h − d·cos 2h) / √(d² + 4τ²)`, where `h` is the observed heading,
//! `d = σθθ − σφφ` and `τ = σθφ`. The smallest δ is the largest `cos 2δ`, so the inner loop is a handful of
//! multiply-adds and a square root. The reported values for the selected step are then computed with the same
//! formulas as the Python code.

use std::fmt;

use rayon::prelude::*;

use crate::stress::{FieldContext, FieldParams, Harmonics, Interior, StressError, TimeTable};

/// Time steps per orbit used when fitting.
pub const STEPS: usize = 360;
/// Orbital eccentricity used when fitting.
pub const ECCENTRICITY: f64 = 0.01;
/// Lower and upper bounds used to map normalized parameters (phase, obliquity, longitude) to degrees.
pub const MIN_VALUES: [f64; 3] = [0.0, 0.1, 0.0];
pub const MAX_VALUES: [f64; 3] = [360.0, 1.0, 360.0];

/// Point sets with at least this many points are matched on the rayon thread pool.
const PARALLEL_POINT_THRESHOLD: usize = 128;

#[derive(Clone, Debug, PartialEq)]
pub enum FitError {
    Stress(StressError),
    ParameterCount(usize),
    NoCusps,
    /// Every cusp's observed heading is NaN or infinite
    NoCuspHeadings,
    ColumnLengths,
    /// A batch larger than the curve was asked for
    BatchSize { batch_size: usize, points: usize },
    /// The batch rows given for a fit cannot be used
    BatchIndices(String),
    /// A model parameter is NaN or infinite
    ParameterNotFinite(Vec<f64>),
    /// The caller asked for the computation to stop
    Interrupted,
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FitError::Stress(error) => error.fmt(f),
            FitError::ParameterCount(count) => {
                write!(f, "expected 2 or 3 parameters (phase, obliquity and optionally longitude), got {count}")
            }
            FitError::NoCusps => f.write_str("the dataset has no cusp points (no rows with isCusp set)"),
            FitError::NoCuspHeadings => f.write_str("no cusp point has a heading that is a finite number"),
            FitError::ColumnLengths => f.write_str("curve columns must all have the same length"),
            FitError::BatchSize { batch_size, points } => write!(
                f,
                "Cannot take a larger sample than population: batch_size is {batch_size} but the curve has {points} points"
            ),
            FitError::BatchIndices(message) => f.write_str(message),
            FitError::ParameterNotFinite(params) => write!(f, "parameters must be finite numbers, got {params:?}"),
            FitError::Interrupted => f.write_str("interrupted"),
        }
    }
}

impl std::error::Error for FitError {}

impl From<StressError> for FitError {
    fn from(error: StressError) -> Self {
        FitError::Stress(error)
    }
}

/// Points along a cycloid: the columns of the curve DataFrame that the fit uses.
#[derive(Clone, Debug, Default)]
pub struct Curve {
    pub point_number: Vec<i64>,
    /// Degrees west
    pub lon: Vec<f64>,
    pub lat: Vec<f64>,
    /// Observed heading in degrees
    pub heading: Vec<f64>,
    pub arc_number: Vec<i64>,
    pub is_cusp: Vec<bool>,
}

impl Curve {
    pub fn new(
        point_number: Vec<i64>,
        lon: Vec<f64>,
        lat: Vec<f64>,
        heading: Vec<f64>,
        arc_number: Vec<i64>,
        is_cusp: Vec<bool>,
    ) -> Result<Self, FitError> {
        let length = point_number.len();
        if [lon.len(), lat.len(), heading.len(), arc_number.len(), is_cusp.len()].iter().any(|&other| other != length)
        {
            return Err(FitError::ColumnLengths);
        }

        Ok(Curve { point_number, lon, lat, heading, arc_number, is_cusp })
    }

    pub fn len(&self) -> usize {
        self.point_number.len()
    }

    pub fn is_empty(&self) -> bool {
        self.point_number.is_empty()
    }

    /// The given rows, in the given order.
    pub fn select(&self, rows: &[usize]) -> Curve {
        let mut selection = Curve::default();
        self.select_into(rows, &mut selection);
        selection
    }

    /// Like [`Curve::select`], reusing the allocations of `selection`.
    pub fn select_into(&self, rows: &[usize], selection: &mut Curve) {
        selection.point_number.clear();
        selection.lon.clear();
        selection.lat.clear();
        selection.heading.clear();
        selection.arc_number.clear();
        selection.is_cusp.clear();

        for &row in rows {
            selection.point_number.push(self.point_number[row]);
            selection.lon.push(self.lon[row]);
            selection.lat.push(self.lat[row]);
            selection.heading.push(self.heading[row]);
            selection.arc_number.push(self.arc_number[row]);
            selection.is_cusp.push(self.is_cusp[row]);
        }
    }

    /// The rows flagged as cusps.
    pub fn cusps(&self) -> Curve {
        let rows: Vec<usize> = (0..self.len()).filter(|&row| self.is_cusp[row]).collect();
        self.select(&rows)
    }
}

/// The Python code fails on a NaN or infinite parameter when it rounds the headings of the stress field.
fn check_finite(params: &[f64]) -> Result<(), FitError> {
    if params.iter().all(|value| value.is_finite()) {
        Ok(())
    } else {
        Err(FitError::ParameterNotFinite(params.to_vec()))
    }
}

/// Stress model parameters in physical units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModelParams {
    /// Spin pole direction in degrees
    pub phase_deg: f64,
    pub obliquity_deg: f64,
    /// Longitude offset added to every point, in degrees
    pub longitude_deg: f64,
}

impl ModelParams {
    /// From optimizer parameters in [0, 1]: phase, obliquity and optionally longitude.
    pub fn from_normalized(params: &[f64]) -> Result<Self, FitError> {
        if params.len() != 2 && params.len() != 3 {
            return Err(FitError::ParameterCount(params.len()));
        }
        check_finite(params)?;

        let denormalize = |index: usize| params[index] * (MAX_VALUES[index] - MIN_VALUES[index]) + MIN_VALUES[index];

        Ok(ModelParams {
            phase_deg: denormalize(0),
            obliquity_deg: denormalize(1),
            longitude_deg: if params.len() == 3 { denormalize(2) } else { 0.0 },
        })
    }

    /// From phase, obliquity and optionally longitude in degrees.
    pub fn from_degrees(params: &[f64]) -> Result<Self, FitError> {
        if params.len() == 2 || params.len() == 3 {
            check_finite(params)?;
        }

        match params {
            [phase, obliquity] => Ok(ModelParams { phase_deg: *phase, obliquity_deg: *obliquity, longitude_deg: 0.0 }),
            [phase, obliquity, longitude] => {
                Ok(ModelParams { phase_deg: *phase, obliquity_deg: *obliquity, longitude_deg: *longitude })
            }
            _ => Err(FitError::ParameterCount(params.len())),
        }
    }

    pub fn field_params(&self) -> FieldParams {
        FieldParams {
            phase_deg: self.phase_deg,
            eccentricity: ECCENTRICITY,
            obliquity_rad: self.obliquity_deg.to_radians(),
            nsr_rad: 0.0,
            steps: STEPS,
        }
    }
}

/// The time step selected for one point and the stress there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PointMatch {
    pub time: usize,
    /// Most tensile principal stress at the selected step, kPa
    pub stress: f64,
    /// Stress heading at the selected step, degrees
    pub heading: f64,
    /// Folded difference between the observed heading and the stress heading, degrees (0 to 90)
    pub delta_heading: f64,
    /// Change in stress from the previous time step
    pub delta_stress: f64,
    /// Largest stress at this point over the whole orbit
    pub overall_max_stress: f64,
    pub stress_pct_of_max: f64,
}

/// Difference between two fracture orientations in degrees. Orientations repeat every 180 degrees.
#[inline]
pub fn heading_difference(observed: f64, stress_heading: f64) -> f64 {
    let difference = (observed - stress_heading).abs() % 180.0;
    difference.min(180.0 - difference)
}

/// Work arrays for [`match_point`], one entry per time step.
#[derive(Clone, Debug, Default)]
pub struct Scratch {
    stress: Vec<f64>,
    score: Vec<f64>,
}

impl Scratch {
    pub fn new(steps: usize) -> Self {
        Scratch { stress: vec![0.0; steps], score: vec![0.0; steps] }
    }
}

fn finish_match(
    harmonics: &Harmonics,
    table: &TimeTable,
    observed_heading: f64,
    time: usize,
    overall_max_stress: f64,
) -> PointMatch {
    let steps = table.steps();
    let (stress, heading) = harmonics.stress_at(table, time);
    let heading = heading.to_degrees();
    let previous = if time == 0 { steps - 1 } else { time - 1 };
    let (previous_stress, _) = harmonics.stress_at(table, previous);

    PointMatch {
        time,
        stress,
        heading,
        delta_heading: heading_difference(observed_heading, heading),
        delta_stress: stress - previous_stress,
        overall_max_stress,
        stress_pct_of_max: stress / overall_max_stress,
    }
}

/// Selects the best time step for one point by computing the stress and heading at every step exactly as the Python
/// code does. Used when the fast scan cannot be (see [`match_point`]) and as the reference in tests.
pub fn match_point_reference(
    harmonics: &Harmonics,
    table: &TimeTable,
    observed_heading: f64,
    positive_only: bool,
) -> Option<PointMatch> {
    if !observed_heading.is_finite() {
        return None;
    }

    let mut overall_max_stress = f64::NEG_INFINITY;
    let mut best: Option<(usize, f64, f64)> = None;

    for step in 0..table.steps() {
        let (stress, heading) = harmonics.stress_at(table, step);
        if stress > overall_max_stress {
            overall_max_stress = stress;
        }

        if positive_only && !(stress > 0.0) {
            continue;
        }

        let delta = heading_difference(observed_heading, heading.to_degrees());
        let better = match best {
            None => true,
            Some((_, best_delta, best_stress)) => delta < best_delta || (delta == best_delta && stress > best_stress),
        };
        if better {
            best = Some((step, delta, stress));
        }
    }

    best.map(|(time, _, _)| finish_match(harmonics, table, observed_heading, time, overall_max_stress))
}

/// Selects the time step whose stress heading is closest to the observed heading (highest stress on a tie, then the
/// earliest step). With `positive_only`, steps without tensile stress are not eligible and `None` is returned when
/// no step is. A point whose observed heading is NaN or infinite has no closest step and also gives `None`.
pub fn match_point(
    harmonics: &Harmonics,
    table: &TimeTable,
    observed_heading: f64,
    positive_only: bool,
    scratch: &mut Scratch,
) -> Option<PointMatch> {
    if !observed_heading.is_finite() {
        return None;
    }

    let steps = table.steps();
    if scratch.stress.len() != steps {
        *scratch = Scratch::new(steps);
    }

    let (sin_2h, cos_2h) = (2.0 * observed_heading.to_radians()).sin_cos();
    let [c0, c1, c2] = harmonics.cos;
    let [s0, s1, s2] = harmonics.sin;

    // First pass: principal stress (Pa) and cos(2δ) at every step. Kept free of branches so it vectorises.
    let mut degenerate = false;
    for (((stress, score), &cos_nt), &sin_nt) in
        scratch.stress.iter_mut().zip(scratch.score.iter_mut()).zip(&table.cos_nt).zip(&table.sin_nt)
    {
        let thth = c0 * cos_nt + s0 * sin_nt;
        let phph = c1 * cos_nt + s1 * sin_nt;
        let thph = c2 * cos_nt + s2 * sin_nt;

        let d = thth - phph;
        let two_tau = 2.0 * thph;
        let radius = (d * d + two_tau * two_tau).sqrt();

        *stress = 0.5 * (thth + phph + radius);
        *score = (two_tau * sin_2h - d * cos_2h) / radius;
        degenerate |= d == 0.0;
    }

    // σθθ == σφφ is a special case in the Python code that the closed form above does not follow
    if degenerate {
        return match_point_reference(harmonics, table, observed_heading, positive_only);
    }

    // Second pass: pick the step
    let mut overall_max_step = 0;
    let mut best: Option<usize> = None;
    for step in 0..steps {
        let stress = scratch.stress[step];
        if stress > scratch.stress[overall_max_step] {
            overall_max_step = step;
        }

        if positive_only && !(stress > 0.0) {
            continue;
        }

        best = match best {
            None => Some(step),
            Some(current) => {
                let score = scratch.score[step];
                let current_score = scratch.score[current];
                if score > current_score || (score == current_score && stress > scratch.stress[current]) {
                    Some(step)
                } else {
                    Some(current)
                }
            }
        };
    }

    let time = best?;
    let (overall_max_stress, _) = harmonics.stress_at(table, overall_max_step);

    Some(finish_match(harmonics, table, observed_heading, time, overall_max_stress))
}

/// How far a series is from monotonic, checking both directions: the smaller of the number of decreases and the
/// number of increases, as a fraction of the series length.
pub fn non_monotonic_error_rate(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut forward_error = 0usize;
    let mut reverse_error = 0usize;
    let mut previous: Option<f64> = None;
    let mut count = 0usize;

    for value in values {
        if let Some(previous) = previous {
            if value > previous {
                reverse_error += 1;
            } else if value < previous {
                forward_error += 1;
            }
        }
        previous = Some(value);
        count += 1;
    }

    forward_error.min(reverse_error) as f64 / count as f64
}

/// Coefficient between 1 and 2 for how monotonic the stress is from cusp to cusp. Uses the first cusp of each arc
/// going forward along the cycloid and the last cusp of each arc going backward, and keeps the better of the two.
fn stress_error_coefficient(cusps: &Curve, matches: &[Option<PointMatch>]) -> f64 {
    let mut order: Vec<usize> = (0..cusps.len()).filter(|&row| matches[row].is_some()).collect();
    order.sort_by_key(|&row| cusps.point_number[row]);

    let first_per_arc = |rows: &mut dyn Iterator<Item = usize>| -> Vec<f64> {
        let mut seen: Vec<i64> = Vec::new();
        let mut stresses = Vec::new();
        for row in rows {
            let arc = cusps.arc_number[row];
            if !seen.contains(&arc) {
                seen.push(arc);
                stresses.push(matches[row].map_or(f64::NAN, |found| found.stress));
            }
        }
        stresses
    };

    let forward = non_monotonic_error_rate(first_per_arc(&mut order.iter().copied()));
    let reverse = non_monotonic_error_rate(first_per_arc(&mut order.iter().rev().copied()));

    1.0 + forward.min(reverse)
}

/// The result of matching a set of points for one set of model parameters.
#[derive(Clone, Debug, Default)]
pub struct Evaluation {
    /// Root mean square of `errors`; NaN when no point could be matched
    pub loss: f64,
    /// Weighted heading error of each matched point, in the order of the points
    pub errors: Vec<f64>,
    /// Position in the batch of each matched point
    pub rows: Vec<usize>,
    pub matches: Vec<PointMatch>,
    pub stress_error: f64,
    /// Time monotonicity coefficient of each matched point's arc
    pub time_errors: Vec<f64>,
}

/// Evaluates the loss for a given interior. Holds the trig table shared by every evaluation.
pub struct Evaluator<'a> {
    interior: &'a Interior,
    table: TimeTable,
}

impl<'a> Evaluator<'a> {
    pub fn new(interior: &'a Interior) -> Self {
        Evaluator { interior, table: TimeTable::new(STEPS) }
    }

    pub fn interior(&self) -> &Interior {
        self.interior
    }

    fn match_points(
        &self,
        context: &FieldContext,
        points: &Curve,
        longitude_shift: f64,
        positive_only: bool,
    ) -> Result<Vec<Option<PointMatch>>, FitError> {
        let match_row = |scratch: &mut Scratch, row: usize| {
            let (lon, lat) = (points.lon[row] + longitude_shift, points.lat[row]);
            let harmonics = context.harmonics(lon, lat);
            if !harmonics.is_finite() {
                return Err(FitError::Stress(StressError::NotANumber { lon, lat }));
            }

            Ok(match_point(&harmonics, &self.table, points.heading[row], positive_only, scratch))
        };

        if points.len() >= PARALLEL_POINT_THRESHOLD {
            (0..points.len()).into_par_iter().map_init(|| Scratch::new(STEPS), match_row).collect()
        } else {
            let mut scratch = Scratch::new(STEPS);
            (0..points.len()).map(|row| match_row(&mut scratch, row)).collect()
        }
    }

    /// Matches `batch` against the stress field for `model` and computes the loss.
    ///
    /// `cusps` are the cusp points used for the cusp-to-cusp stress coefficient. The longitude offset is always
    /// applied to the batch; it is applied to the cusps only with `shift_cusps` (the optimizer's objective does not
    /// shift them, `match_stresses` does).
    pub fn evaluate(
        &self,
        batch: &Curve,
        cusps: &Curve,
        model: &ModelParams,
        shift_cusps: bool,
    ) -> Result<Evaluation, FitError> {
        if cusps.is_empty() {
            return Err(FitError::NoCusps);
        }

        let context = FieldContext::new(self.interior, &model.field_params())?;

        let cusp_shift = if shift_cusps { model.longitude_deg } else { 0.0 };
        let cusp_matches = self.match_points(&context, cusps, cusp_shift, false)?;
        // A cusp has a match unless its heading is not a number. The Python code fails without any (on a `None`)
        if cusp_matches.iter().all(Option::is_none) {
            return Err(FitError::NoCuspHeadings);
        }
        let stress_error = stress_error_coefficient(cusps, &cusp_matches);

        let point_matches = self.match_points(&context, batch, model.longitude_deg, true)?;

        let mut rows = Vec::with_capacity(batch.len());
        let mut matches = Vec::with_capacity(batch.len());
        for (row, found) in point_matches.into_iter().enumerate() {
            if let Some(found) = found {
                rows.push(row);
                matches.push(found);
            }
        }

        let time_errors = time_error_coefficients(batch, &rows, &matches);

        let errors: Vec<f64> = matches
            .iter()
            .zip(&time_errors)
            .map(|(found, &time_error)| {
                found.delta_heading * (1.0 + (1.0 - found.stress_pct_of_max)) * stress_error * time_error
            })
            .collect();

        let loss = if errors.is_empty() {
            f64::NAN
        } else {
            (errors.iter().map(|error| error * error).sum::<f64>() / errors.len() as f64).sqrt()
        };

        Ok(Evaluation { loss, errors, rows, matches, stress_error, time_errors })
    }

    /// The loss for normalized optimizer parameters, with cusps left unshifted as in the optimizer's objective.
    pub fn loss(&self, batch: &Curve, cusps: &Curve, params: &[f64]) -> Result<f64, FitError> {
        let model = ModelParams::from_normalized(params)?;
        Ok(self.evaluate(batch, cusps, &model, false)?.loss)
    }

    /// The loss, its central finite-difference gradient with respect to each normalized parameter, and the
    /// per-point errors. A parameter whose stepped loss is not finite gets a gradient of zero.
    pub fn loss_and_gradient(
        &self,
        batch: &Curve,
        cusps: &Curve,
        params: &[f64],
        gradient_step: f64,
    ) -> Result<(f64, Vec<f64>, Vec<f64>), FitError> {
        let model = ModelParams::from_normalized(params)?;
        let evaluation = self.evaluate(batch, cusps, &model, false)?;

        let mut gradient = vec![0.0; params.len()];
        let mut stepped = params.to_vec();
        for index in 0..params.len() {
            stepped[index] = params[index] + gradient_step;
            let loss_up = self.loss(batch, cusps, &stepped)?;
            stepped[index] = params[index] - gradient_step;
            let loss_down = self.loss(batch, cusps, &stepped)?;
            stepped[index] = params[index];

            let slope = (loss_up - loss_down) / (2.0 * gradient_step);
            gradient[index] = if slope.is_finite() { slope } else { 0.0 };
        }

        Ok((evaluation.loss, gradient, evaluation.errors))
    }

    /// The loss on the whole curve for each row of normalized parameters.
    pub fn full_curve_losses(&self, curve: &Curve, params: &[Vec<f64>]) -> Result<Vec<f64>, FitError> {
        let cusps = curve.cusps();
        params.par_iter().map(|row| self.loss(curve, &cusps, row)).collect()
    }
}

/// For each matched point, a coefficient between 1 and 2 for how monotonic the selected time steps are along the
/// point's arc (considering only the matched points of that arc).
fn time_error_coefficients(batch: &Curve, rows: &[usize], matches: &[PointMatch]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&index| (batch.arc_number[rows[index]], batch.point_number[rows[index]]));

    let mut coefficients = vec![1.0; rows.len()];
    let mut start = 0;
    while start < order.len() {
        let arc = batch.arc_number[rows[order[start]]];
        let mut end = start;
        while end < order.len() && batch.arc_number[rows[order[end]]] == arc {
            end += 1;
        }

        let times = order[start..end].iter().map(|&index| {
            let time = matches[index].time as f64;
            // Steps before the half orbit are treated as belonging to the next orbit
            if time < 180.0 {
                time + 360.0
            } else {
                time
            }
        });
        let coefficient = 1.0 + non_monotonic_error_rate(times);

        for &index in &order[start..end] {
            coefficients[index] = coefficient;
        }
        start = end;
    }

    coefficients
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stress::tests::interior1;

    fn sample_curve() -> Curve {
        // Three arcs of eight points, cusps at each end of an arc
        let mut curve = Curve::default();
        for arc in 0..3 {
            for index in 0..8 {
                let position = (arc * 8 + index) as f64;
                curve.point_number.push(arc * 8 + index + 1);
                curve.lon.push(200.0 + 1.3 * position);
                curve.lat.push(-40.0 + 0.9 * position + 2.0 * (position * 0.7).sin());
                curve.heading.push(190.0 + (position * 37.0) % 160.0);
                curve.arc_number.push(arc + 1);
                curve.is_cusp.push(index == 0 || index == 7);
            }
        }
        curve
    }

    #[test]
    fn heading_difference_folds_at_180() {
        assert!((heading_difference(181.0, 359.0) - 2.0).abs() < 1e-12);
        assert!((heading_difference(190.0, 280.0) - 90.0).abs() < 1e-12);
        assert_eq!(heading_difference(200.0, 200.0), 0.0);
    }

    #[test]
    fn error_rate_counts_the_smaller_direction() {
        assert_eq!(non_monotonic_error_rate([1.0, 2.0, 3.0, 4.0]), 0.0);
        assert_eq!(non_monotonic_error_rate([4.0, 3.0, 2.0, 1.0]), 0.0);
        assert_eq!(non_monotonic_error_rate([1.0, 2.0, 1.5, 4.0]), 0.25);
        assert_eq!(non_monotonic_error_rate([1.0, 1.0, 1.0]), 0.0);
    }

    #[test]
    fn fast_match_agrees_with_reference() {
        let interior = interior1();
        let table = TimeTable::new(STEPS);
        let mut scratch = Scratch::new(STEPS);
        let mut compared = 0;

        for &(phase_deg, obliquity_deg) in &[(0.0, 0.1), (144.0, 0.7), (271.5, 1.0), (33.3, 0.42)] {
            let model = ModelParams { phase_deg, obliquity_deg, longitude_deg: 0.0 };
            let context = FieldContext::new(&interior, &model.field_params()).unwrap();

            for lat_index in 0..15 {
                for lon_index in 0..18 {
                    let harmonics = context.harmonics(7.0 + 19.0 * lon_index as f64, -70.0 + 10.0 * lat_index as f64);
                    for heading_index in 0..9 {
                        let observed = 181.0 + 20.0 * heading_index as f64;
                        for positive_only in [true, false] {
                            let fast = match_point(&harmonics, &table, observed, positive_only, &mut scratch);
                            let reference = match_point_reference(&harmonics, &table, observed, positive_only);
                            assert_eq!(fast.map(|found| found.time), reference.map(|found| found.time));

                            if let (Some(fast), Some(reference)) = (fast, reference) {
                                assert!((fast.stress - reference.stress).abs() < 1e-9);
                                assert!((fast.delta_heading - reference.delta_heading).abs() < 1e-9);
                                assert!((fast.overall_max_stress - reference.overall_max_stress).abs() < 1e-9);
                                compared += 1;
                            }
                        }
                    }
                }
            }
        }

        assert!(compared > 15_000);
    }

    #[test]
    fn zero_stress_matches_nothing_when_positive_only() {
        let harmonics = Harmonics::default();
        let table = TimeTable::new(STEPS);
        let mut scratch = Scratch::new(STEPS);

        assert_eq!(match_point(&harmonics, &table, 200.0, true, &mut scratch), None);
        assert!(match_point(&harmonics, &table, 200.0, false, &mut scratch).is_some());
    }

    #[test]
    fn loss_is_nan_and_gradient_zero_when_nothing_matches() {
        let mut interior = interior1();
        interior.rigidity = 0.0;
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let cusps = curve.cusps();

        let (loss, gradient, errors) = evaluator.loss_and_gradient(&curve, &cusps, &[0.4, 0.67], 0.02).unwrap();

        assert!(loss.is_nan());
        assert!(errors.is_empty());
        assert_eq!(gradient, vec![0.0, 0.0]);
    }

    #[test]
    fn loss_is_rms_of_point_errors() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams::from_normalized(&[0.4, 0.67, 0.3]).unwrap();

        let evaluation = evaluator.evaluate(&curve, &curve.cusps(), &model, false).unwrap();

        assert_eq!(evaluation.errors.len(), curve.len());
        let mean_square = evaluation.errors.iter().map(|e| e * e).sum::<f64>() / curve.len() as f64;
        assert!((evaluation.loss - mean_square.sqrt()).abs() < 1e-12);
        assert!(evaluation.stress_error >= 1.0 && evaluation.stress_error <= 2.0);
        assert!(evaluation.time_errors.iter().all(|&value| (1.0..=2.0).contains(&value)));
    }

    #[test]
    fn shifting_cusps_changes_only_the_stress_coefficient() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams { phase_deg: 100.0, obliquity_deg: 0.5, longitude_deg: 40.0 };

        let unshifted = evaluator.evaluate(&curve, &curve.cusps(), &model, false).unwrap();
        let shifted = evaluator.evaluate(&curve, &curve.cusps(), &model, true).unwrap();

        assert_eq!(unshifted.matches, shifted.matches);
        assert_eq!(unshifted.time_errors, shifted.time_errors);
    }

    #[test]
    fn parameter_count_is_checked() {
        assert_eq!(ModelParams::from_normalized(&[0.5]).unwrap_err(), FitError::ParameterCount(1));
        assert_eq!(ModelParams::from_degrees(&[1.0, 2.0, 3.0, 4.0]).unwrap_err(), FitError::ParameterCount(4));

        let model = ModelParams::from_normalized(&[0.5, 0.5]).unwrap();
        assert_eq!(model, ModelParams { phase_deg: 180.0, obliquity_deg: 0.55, longitude_deg: 0.0 });
    }

    #[test]
    fn parameters_that_are_not_finite_are_an_error() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for params in [vec![bad, 0.5], vec![0.3, bad], vec![0.3, 0.5, bad]] {
                assert!(matches!(ModelParams::from_normalized(&params), Err(FitError::ParameterNotFinite(_))));
                assert!(matches!(ModelParams::from_degrees(&params), Err(FitError::ParameterNotFinite(_))));
            }
        }

        let message = ModelParams::from_normalized(&[f64::NAN, 0.5]).unwrap_err().to_string();
        assert_eq!(message, "parameters must be finite numbers, got [NaN, 0.5]");
    }

    #[test]
    fn coordinates_that_are_not_finite_are_an_error_for_batch_points_and_cusps() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams::from_normalized(&[0.4, 0.67]).unwrap();
        let is_not_a_number =
            |result: Result<Evaluation, FitError>| matches!(result, Err(FitError::Stress(StressError::NotANumber { .. })));

        for bad in [f64::NAN, f64::INFINITY] {
            // Row 3 is an ordinary point, row 7 a cusp
            for row in [3, 7] {
                let mut bad_lon = curve.clone();
                bad_lon.lon[row] = bad;
                let mut bad_lat = curve.clone();
                bad_lat.lat[row] = bad;

                assert!(is_not_a_number(evaluator.evaluate(&bad_lon, &curve.cusps(), &model, false)));
                assert!(is_not_a_number(evaluator.evaluate(&bad_lat, &curve.cusps(), &model, false)));
            }

            let mut bad_cusp = curve.clone();
            bad_cusp.lon[7] = bad;
            assert!(is_not_a_number(evaluator.evaluate(&curve, &bad_cusp.cusps(), &model, false)));
        }
    }

    #[test]
    fn a_point_whose_heading_is_not_finite_is_left_out() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams::from_normalized(&[0.4, 0.67]).unwrap();

        let rows: Vec<usize> = (0..curve.len()).filter(|&row| row != 3).collect();
        let without = evaluator.evaluate(&curve.select(&rows), &curve.cusps(), &model, false).unwrap();

        for bad in [f64::NAN, f64::INFINITY] {
            let mut changed = curve.clone();
            changed.heading[3] = bad;
            let evaluation = evaluator.evaluate(&changed, &curve.cusps(), &model, false).unwrap();

            assert_eq!(evaluation.rows, rows);
            assert_eq!(evaluation.errors, without.errors);
            assert_eq!(evaluation.loss, without.loss);

            // A cusp without a heading does not count towards the cusp-to-cusp coefficient either
            let table = TimeTable::new(STEPS);
            let context = FieldContext::new(&interior, &model.field_params()).unwrap();
            let harmonics = context.harmonics(210.0, -20.0);
            assert_eq!(match_point(&harmonics, &table, bad, false, &mut Scratch::new(STEPS)), None);
            assert_eq!(match_point_reference(&harmonics, &table, bad, false), None);
        }
    }

    #[test]
    fn cusps_without_any_heading_are_an_error() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams::from_normalized(&[0.4, 0.67]).unwrap();
        let mut cusps = curve.cusps();
        cusps.heading.fill(f64::NAN);

        assert_eq!(evaluator.evaluate(&curve, &cusps, &model, false).unwrap_err(), FitError::NoCuspHeadings);

        // One cusp with a heading is enough
        cusps.heading[2] = 200.0;
        assert!(evaluator.evaluate(&curve, &cusps, &model, false).unwrap().loss.is_finite());
    }

    #[test]
    fn no_cusps_is_an_error() {
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let curve = sample_curve();
        let model = ModelParams::from_normalized(&[0.4, 0.67]).unwrap();

        assert_eq!(evaluator.evaluate(&curve, &Curve::default(), &model, false).unwrap_err(), FitError::NoCusps);
    }

    #[test]
    fn large_point_sets_match_the_serial_path() {
        // Enough points to take the rayon branch
        let interior = interior1();
        let evaluator = Evaluator::new(&interior);
        let small = sample_curve();
        let rows: Vec<usize> = (0..PARALLEL_POINT_THRESHOLD + 40).map(|index| index % small.len()).collect();
        let large = small.select(&rows);
        let model = ModelParams::from_normalized(&[0.2, 0.9]).unwrap();
        let context = FieldContext::new(&interior, &model.field_params()).unwrap();

        let parallel = evaluator.match_points(&context, &large, 0.0, true).unwrap();
        let serial = evaluator.match_points(&context, &small, 0.0, true).unwrap();

        for (index, found) in parallel.iter().enumerate() {
            assert_eq!(*found, serial[index % small.len()]);
        }
    }
}
