//! Fit metrics added to a matched cycloid: segment and cumulative lengths, stress intensity, and how fast the
//! heading changes along the curve. A port of `fitting.add_metrics`.

use std::collections::HashMap;
use std::f64::consts::PI;

#[derive(Clone, Debug, Default)]
pub struct FitMetrics {
    /// Great-circle distance from the previous point (0 for the first point), km
    pub seg_length_km: Vec<f64>,
    /// Great-circle distance to the next point (0 for the last point), km
    pub seg_length_km_reverse: Vec<f64>,
    pub cumulative_cycloid_length: Vec<f64>,
    pub cumulative_cycloid_length_reverse: Vec<f64>,
    pub cumulative_arc_length: Vec<f64>,
    pub cumulative_arc_length_reverse: Vec<f64>,
    pub k_stress: Vec<f64>,
    pub k_stress_reverse: Vec<f64>,
    pub heading_change_rate: Vec<f64>,
    pub heading_acceleration: Vec<f64>,
}

/// Haversine distance between two points given in degrees, on a sphere of the given radius.
#[inline]
fn arc_distance(lon: f64, lat: f64, other_lon: f64, other_lat: f64, radius: f64) -> f64 {
    let (lon, lat) = (lon.to_radians(), lat.to_radians());
    let (other_lon, other_lat) = (other_lon.to_radians(), other_lat.to_radians());

    let c1 = ((lat - other_lat) / 2.0).sin().powi(2);
    let c2 = ((lon - other_lon) / 2.0).sin().powi(2);

    2.0 * radius * (c1 + lat.cos() * other_lat.cos() * c2).sqrt().asin()
}

/// Stress intensity factor for a crack of the given length (stress in kPa, length in km).
#[inline]
fn k_stress(stress: f64, length: f64) -> f64 {
    (1.12 * stress * 1000.0 * (PI * length * 1000.0).sqrt()) / 1000.0
}

/// Absolute rate of change of `y` with respect to `x` between consecutive points; 0 for the first point.
fn change_rate(x: &[f64], y: &[f64]) -> Vec<f64> {
    let mut changes = Vec::with_capacity(x.len());
    if x.is_empty() {
        return changes;
    }

    changes.push(0.0);
    for index in 1..x.len() {
        changes.push(((y[index] - y[index - 1]) / (x[index] - x[index - 1])).abs());
    }

    changes
}

/// Computes the metrics for points given in curve order. `heading` is the observed heading and `stress` the matched
/// stress in kPa.
pub fn fit_metrics(
    lon: &[f64],
    lat: &[f64],
    heading: &[f64],
    stress: &[f64],
    arc_number: &[i64],
    radius_km: f64,
) -> FitMetrics {
    let count = lon.len();

    let mut seg_length_km = vec![0.0; count];
    let mut seg_length_km_reverse = vec![0.0; count];
    for index in 1..count {
        seg_length_km[index] = arc_distance(lon[index], lat[index], lon[index - 1], lat[index - 1], radius_km);
        seg_length_km_reverse[index - 1] =
            arc_distance(lon[index - 1], lat[index - 1], lon[index], lat[index], radius_km);
    }

    let mut cumulative_cycloid_length = vec![0.0; count];
    let mut cumulative_arc_length = vec![0.0; count];
    let mut total = 0.0;
    let mut arc_totals: HashMap<i64, f64> = HashMap::new();
    for index in 0..count {
        total += seg_length_km[index];
        cumulative_cycloid_length[index] = total;

        let arc_total = arc_totals.entry(arc_number[index]).or_insert(0.0);
        *arc_total += seg_length_km[index];
        cumulative_arc_length[index] = *arc_total;
    }

    let mut cumulative_cycloid_length_reverse = vec![0.0; count];
    let mut cumulative_arc_length_reverse = vec![0.0; count];
    let mut total = 0.0;
    let mut arc_totals: HashMap<i64, f64> = HashMap::new();
    for index in (0..count).rev() {
        total += seg_length_km_reverse[index];
        cumulative_cycloid_length_reverse[index] = total;

        let arc_total = arc_totals.entry(arc_number[index]).or_insert(0.0);
        *arc_total += seg_length_km_reverse[index];
        cumulative_arc_length_reverse[index] = *arc_total;
    }

    let k = (0..count).map(|index| k_stress(stress[index], cumulative_arc_length[index])).collect();
    let k_reverse = (0..count).map(|index| k_stress(stress[index], cumulative_arc_length_reverse[index])).collect();

    let heading_change_rate = change_rate(lon, heading);
    let heading_acceleration = change_rate(lon, &heading_change_rate);

    FitMetrics {
        seg_length_km,
        seg_length_km_reverse,
        cumulative_cycloid_length,
        cumulative_cycloid_length_reverse,
        cumulative_arc_length,
        cumulative_arc_length_reverse,
        k_stress: k,
        k_stress_reverse: k_reverse,
        heading_change_rate,
        heading_acceleration,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn metrics() -> FitMetrics {
        // Two arcs of three points along the equator, one degree apart
        let lon = [10.0, 11.0, 12.0, 13.0, 14.0, 15.0];
        let lat = [0.0; 6];
        let heading = [200.0, 202.0, 206.0, 206.0, 203.0, 201.0];
        let stress = [10.0; 6];
        let arcs = [1, 1, 1, 2, 2, 2];
        fit_metrics(&lon, &lat, &heading, &stress, &arcs, 1562.0)
    }

    fn close(actual: f64, expected: f64) -> bool {
        (actual - expected).abs() <= 1e-9 * expected.abs().max(1.0)
    }

    #[test]
    fn segment_lengths_are_one_degree_of_arc() {
        let degree = 1562.0 * PI / 180.0;
        let metrics = metrics();

        assert_eq!(metrics.seg_length_km[0], 0.0);
        assert!(metrics.seg_length_km[1..].iter().all(|&length| close(length, degree)));
        assert_eq!(metrics.seg_length_km_reverse[5], 0.0);
        assert!(metrics.seg_length_km_reverse[..5].iter().all(|&length| close(length, degree)));
    }

    #[test]
    fn cumulative_lengths_run_forward_and_backward() {
        let degree = 1562.0 * PI / 180.0;
        let metrics = metrics();

        assert!(close(metrics.cumulative_cycloid_length[5], 5.0 * degree));
        assert!(close(metrics.cumulative_cycloid_length_reverse[0], 5.0 * degree));
        assert_eq!(metrics.cumulative_cycloid_length_reverse[5], 0.0);

        // Arc totals restart at each arc; the first point of an arc still carries the step from the previous point
        assert!(close(metrics.cumulative_arc_length[2], 2.0 * degree));
        assert!(close(metrics.cumulative_arc_length[3], degree));
        assert!(close(metrics.cumulative_arc_length_reverse[3], 2.0 * degree));
        assert!(close(metrics.cumulative_arc_length_reverse[2], degree));
    }

    #[test]
    fn k_stress_scales_with_root_length() {
        let metrics = metrics();
        let expected = 1.12 * 10.0 * (PI * metrics.cumulative_arc_length[2] * 1000.0).sqrt();
        assert!(close(metrics.k_stress[2], expected));
        assert_eq!(metrics.k_stress[0], 0.0);
    }

    #[test]
    fn heading_change_rates_are_absolute_differences() {
        let metrics = metrics();
        assert_eq!(metrics.heading_change_rate, vec![0.0, 2.0, 4.0, 0.0, 3.0, 2.0]);
        assert_eq!(metrics.heading_acceleration, vec![0.0, 2.0, 2.0, 4.0, 3.0, 1.0]);
    }

    #[test]
    fn empty_input_gives_empty_metrics() {
        let metrics = fit_metrics(&[], &[], &[], &[], &[], 1562.0);
        assert!(metrics.seg_length_km.is_empty() && metrics.heading_acceleration.is_empty());
    }
}
