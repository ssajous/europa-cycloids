//! Bézier fitting of cycloid arcs: a port of `curves/fitCurves.py` (Schneider's algorithm from Graphics Gems),
//! `curves/bezier.py`, and the resampling done by `fitting.fit_arc` / `fitting.create_cycloid_bezier`.
//!
//! The quirks of the Python version are kept on purpose so both give the same curves: the squared distance from
//! `compute_max_error` is compared directly with the error bound, the reparameterisation loop is gated on
//! `error²`, and the resampled points stop one step short of the end of each Bézier segment.

use std::fmt;

use crate::stress::round_heading;

pub type Point = [f64; 2];
/// The four control points of a cubic Bézier curve.
pub type Bezier = [Point; 4];

#[derive(Clone, Debug, PartialEq)]
pub enum BezierError {
    TooFewPoints { arc: usize, points: usize },
}

impl fmt::Display for BezierError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BezierError::TooFewPoints { arc, points } => {
                write!(f, "arc {arc} has {points} point(s); an arc needs at least two points")
            }
        }
    }
}

impl std::error::Error for BezierError {}

#[inline]
fn add(a: Point, b: Point) -> Point {
    [a[0] + b[0], a[1] + b[1]]
}

#[inline]
fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn scale(a: Point, factor: f64) -> Point {
    [a[0] * factor, a[1] * factor]
}

#[inline]
fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}

#[inline]
fn normalize(a: Point) -> Point {
    let length = norm(a);
    [a[0] / length, a[1] / length]
}

/// Evaluates a cubic Bézier at `t`.
#[inline]
pub fn q(curve: &Bezier, t: f64) -> Point {
    let s = 1.0 - t;
    let w0 = s.powf(3.0);
    let w1 = 3.0 * s.powf(2.0) * t;
    let w2 = 3.0 * s * t.powf(2.0);
    let w3 = t.powf(3.0);
    add(add(add(scale(curve[0], w0), scale(curve[1], w1)), scale(curve[2], w2)), scale(curve[3], w3))
}

/// First derivative of a cubic Bézier at `t`.
#[inline]
fn q_prime(curve: &Bezier, t: f64) -> Point {
    let s = 1.0 - t;
    add(
        add(
            scale(sub(curve[1], curve[0]), 3.0 * s.powf(2.0)),
            scale(sub(curve[2], curve[1]), 6.0 * s * t),
        ),
        scale(sub(curve[3], curve[2]), 3.0 * t.powf(2.0)),
    )
}

/// Second derivative of a cubic Bézier at `t`.
#[inline]
fn q_prime_prime(curve: &Bezier, t: f64) -> Point {
    let s = 1.0 - t;
    add(
        scale(add(sub(curve[2], scale(curve[1], 2.0)), curve[0]), 6.0 * s),
        scale(add(sub(curve[3], scale(curve[2], 2.0)), curve[1]), 6.0 * t),
    )
}

#[inline]
fn lerp(a: Point, b: Point, t: f64) -> Point {
    add(scale(a, 1.0 - t), scale(b, t))
}

/// The two points of the final de Casteljau segment at `t`; their direction is the tangent of the curve.
#[inline]
pub fn find_cubic_r_points(curve: &Bezier, t: f64) -> [Point; 2] {
    let q0 = lerp(curve[0], curve[1], t);
    let q1 = lerp(curve[1], curve[2], t);
    let q2 = lerp(curve[2], curve[3], t);

    [lerp(q0, q1, t), lerp(q1, q2, t)]
}

/// Heading in degrees from the first point to the second, folded so the value is always above 180.
#[inline]
pub fn find_heading(points: &[Point; 2]) -> f64 {
    let rise = points[1][1] - points[0][1]; // latitudes
    let run = points[1][0] - points[0][0]; // longitudes

    let mut degrees = run.atan2(rise).to_degrees();
    if degrees < 0.0 {
        degrees += 360.0;
    }

    if degrees > 180.0 {
        degrees
    } else {
        degrees + 180.0
    }
}

/// Fits one or more cubic Béziers to a list of points. `points` must hold at least two points.
pub fn fit_curve(points: &[Point], max_error: f64) -> Vec<Bezier> {
    let last = points.len() - 1;
    let left_tangent = normalize(sub(points[1], points[0]));
    let right_tangent = normalize(sub(points[last - 1], points[last]));

    let mut curves = Vec::new();
    fit_cubic(points, left_tangent, right_tangent, max_error, &mut curves);
    curves
}

fn fit_cubic(points: &[Point], left_tangent: Point, right_tangent: Point, error: f64, curves: &mut Vec<Bezier>) {
    // Use a heuristic if the region only has two points in it
    if points.len() == 2 {
        let dist = norm(sub(points[0], points[1])) / 3.0;
        curves.push([
            points[0],
            add(points[0], scale(left_tangent, dist)),
            add(points[1], scale(right_tangent, dist)),
            points[1],
        ]);
        return;
    }

    // Parameterize the points and attempt to fit a curve
    let mut u = chord_length_parameterize(points);
    let mut curve = generate_bezier(points, &u, left_tangent, right_tangent);
    let (mut max_error, mut split_point) = compute_max_error(points, &curve, &u);
    if max_error < error {
        curves.push(curve);
        return;
    }

    // If the error is not too large, try some reparameterization and iteration
    if max_error < error * error {
        for _ in 0..20 {
            let u_prime = reparameterize(&curve, points, &u);
            curve = generate_bezier(points, &u_prime, left_tangent, right_tangent);
            (max_error, split_point) = compute_max_error(points, &curve, &u_prime);
            if max_error < error {
                curves.push(curve);
                return;
            }
            u = u_prime;
        }
    }

    // Fitting failed: split at the point of maximum error and fit each side
    let center_tangent = normalize(sub(points[split_point - 1], points[split_point + 1]));
    fit_cubic(&points[..=split_point], left_tangent, center_tangent, error, curves);
    fit_cubic(&points[split_point..], scale(center_tangent, -1.0), right_tangent, error, curves);
}

fn generate_bezier(points: &[Point], parameters: &[f64], left_tangent: Point, right_tangent: Point) -> Bezier {
    let first = points[0];
    let last = points[points.len() - 1];
    let endpoints: Bezier = [first, first, last, last];

    let mut c = [[0.0_f64; 2]; 2];
    let mut x = [0.0_f64; 2];

    for (&point, &u) in points.iter().zip(parameters) {
        let a0 = scale(scale(scale(left_tangent, 3.0), (1.0 - u).powf(2.0)), u);
        let a1 = scale(scale(scale(right_tangent, 3.0), 1.0 - u), u.powf(2.0));

        c[0][0] += dot(a0, a0);
        c[0][1] += dot(a0, a1);
        c[1][0] += dot(a0, a1);
        c[1][1] += dot(a1, a1);

        let tmp = sub(point, q(&endpoints, u));

        x[0] += dot(a0, tmp);
        x[1] += dot(a1, tmp);
    }

    let det_c0_c1 = c[0][0] * c[1][1] - c[1][0] * c[0][1];
    let det_c0_x = c[0][0] * x[1] - c[1][0] * x[0];
    let det_x_c1 = x[0] * c[1][1] - x[1] * c[0][1];

    let alpha_l = if det_c0_c1 == 0.0 { 0.0 } else { det_x_c1 / det_c0_c1 };
    let alpha_r = if det_c0_c1 == 0.0 { 0.0 } else { det_c0_x / det_c0_c1 };

    // If an alpha is negative (or tiny), fall back on the Wu/Barsky heuristic
    let seg_length = norm(sub(first, last));
    let epsilon = 1.0e-6 * seg_length;

    if alpha_l < epsilon || alpha_r < epsilon {
        [
            first,
            add(first, scale(left_tangent, seg_length / 3.0)),
            add(last, scale(right_tangent, seg_length / 3.0)),
            last,
        ]
    } else {
        [first, add(first, scale(left_tangent, alpha_l)), add(last, scale(right_tangent, alpha_r)), last]
    }
}

fn reparameterize(curve: &Bezier, points: &[Point], parameters: &[f64]) -> Vec<f64> {
    points.iter().zip(parameters).map(|(&point, &u)| newton_raphson_root_find(curve, point, u)).collect()
}

fn newton_raphson_root_find(curve: &Bezier, point: Point, u: f64) -> f64 {
    let d = sub(q(curve, u), point);
    let first = q_prime(curve, u);
    let second = q_prime_prime(curve, u);

    let numerator = d[0] * first[0] + d[1] * first[1];
    let denominator = (first[0] * first[0] + d[0] * second[0]) + (first[1] * first[1] + d[1] * second[1]);

    if denominator == 0.0 {
        u
    } else {
        u - numerator / denominator
    }
}

fn chord_length_parameterize(points: &[Point]) -> Vec<f64> {
    let mut u = Vec::with_capacity(points.len());
    u.push(0.0);
    for index in 1..points.len() {
        let previous: f64 = u[index - 1];
        u.push(previous + norm(sub(points[index], points[index - 1])));
    }

    let total = u[u.len() - 1];
    for value in u.iter_mut() {
        *value /= total;
    }

    u
}

/// Largest squared distance between the points and the curve, and the index of the point where it occurs.
fn compute_max_error(points: &[Point], curve: &Bezier, parameters: &[f64]) -> (f64, usize) {
    let mut max_dist = 0.0;
    let mut split_point = points.len() / 2;

    for (index, (&point, &u)) in points.iter().zip(parameters).enumerate() {
        let dist = norm(sub(q(curve, u), point)).powf(2.0);
        if dist > max_dist {
            max_dist = dist;
            split_point = index;
        }
    }

    (max_dist, split_point)
}

/// A cycloid resampled along its fitted Bézier curves, in the column layout of `fitting.create_cycloid_bezier`.
#[derive(Clone, Debug, Default)]
pub struct CycloidCurve {
    pub point_number: Vec<i64>,
    pub lon: Vec<f64>,
    pub lat: Vec<f64>,
    pub heading: Vec<f64>,
    pub heading_category: Vec<f64>,
    pub is_cusp: Vec<bool>,
    pub arc_number: Vec<i64>,
}

/// The sample times `np.arange(0, 1, 1 / output_points)`.
fn sample_times(output_points: usize) -> Vec<f64> {
    let step = 1.0 / output_points as f64;
    let count = (1.0 / step).ceil() as usize;
    (0..count).map(|index| index as f64 * step).collect()
}

/// Fits each arc of a cycloid with Bézier curves and resamples them at `points_per_curve` evenly spaced parameter
/// values per Bézier segment. The first and last point of every arc are flagged as cusps.
pub fn create_cycloid_bezier(
    arcs: &[Vec<Point>],
    points_per_curve: usize,
    max_error: f64,
    tolerance: f64,
) -> Result<CycloidCurve, BezierError> {
    let times = sample_times(points_per_curve);
    let mut curve = CycloidCurve::default();

    for (arc_index, arc) in arcs.iter().enumerate() {
        if arc.len() < 2 {
            return Err(BezierError::TooFewPoints { arc: arc_index + 1, points: arc.len() });
        }

        let arc_start = curve.lon.len();

        for control in fit_curve(arc, max_error) {
            for &time in &times {
                let point = q(&control, time);
                let heading = find_heading(&find_cubic_r_points(&control, time));

                curve.point_number.push(curve.lon.len() as i64 + 1);
                curve.lon.push(point[0]);
                curve.lat.push(point[1]);
                curve.heading.push(heading);
                curve.heading_category.push(round_heading(heading, tolerance));
                curve.is_cusp.push(false);
                curve.arc_number.push(arc_index as i64 + 1);
            }
        }

        let arc_end = curve.lon.len();
        if arc_end > arc_start {
            curve.is_cusp[arc_start] = true;
            curve.is_cusp[arc_end - 1] = true;
        }
    }

    Ok(curve)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bezier_passes_through_its_end_points() {
        let curve: Bezier = [[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 0.0]];
        assert_eq!(q(&curve, 0.0), [0.0, 0.0]);
        assert_eq!(q(&curve, 1.0), [4.0, 0.0]);
    }

    #[test]
    fn heading_is_always_above_180() {
        // Headings are folded into (180, 360]: north and south both read 180, east and west both read 270
        assert_eq!(find_heading(&[[0.0, 0.0], [0.0, 1.0]]), 180.0);
        assert_eq!(find_heading(&[[0.0, 0.0], [1.0, 0.0]]), 270.0);
        assert_eq!(find_heading(&[[0.0, 0.0], [-1.0, 0.0]]), 270.0);
        assert!((find_heading(&[[0.0, 0.0], [-1.0, -1.0]]) - 225.0).abs() < 1e-12);
    }

    #[test]
    fn sample_times_stop_short_of_one() {
        let times = sample_times(100);
        assert_eq!(times.len(), 100);
        assert_eq!(times[0], 0.0);
        assert!(times[99] < 1.0);
        assert_eq!(sample_times(1000).len(), 1000);
    }

    #[test]
    fn two_point_arc_is_a_straight_segment() {
        let curves = fit_curve(&[[0.0, 0.0], [3.0, 0.0]], 0.1);
        assert_eq!(curves.len(), 1);
        assert_eq!(curves[0][0], [0.0, 0.0]);
        assert_eq!(curves[0][1], [1.0, 0.0]);
        assert_eq!(curves[0][2], [2.0, 0.0]);
        assert_eq!(curves[0][3], [3.0, 0.0]);
    }

    #[test]
    fn cusps_are_first_and_last_point_of_each_arc() {
        let arc: Vec<Point> = (0..10).map(|i| [i as f64, (i as f64 * 0.4).sin()]).collect();
        let curve = create_cycloid_bezier(&[arc.clone(), arc], 10, 0.5, 1.0).unwrap();

        let per_arc = curve.lon.len() / 2;
        assert_eq!(curve.point_number, (1..=curve.lon.len() as i64).collect::<Vec<_>>());
        for (index, &is_cusp) in curve.is_cusp.iter().enumerate() {
            let position = index % per_arc;
            assert_eq!(is_cusp, position == 0 || position == per_arc - 1);
        }
        assert_eq!(curve.arc_number[0], 1);
        assert_eq!(curve.arc_number[curve.lon.len() - 1], 2);
    }

    #[test]
    fn single_point_arc_is_an_error() {
        let result = create_cycloid_bezier(&[vec![[1.0, 2.0]]], 10, 0.1, 1.0);
        assert_eq!(result.unwrap_err(), BezierError::TooFewPoints { arc: 1, points: 1 });
    }
}
