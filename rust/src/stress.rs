//! SIMON viscoelastic tidal stress: a port of `StressEquations.py` (itself a port of `StressCalcModuleVisco.C`).
//!
//! Two implementations live here:
//!
//! * [`get_stress`] follows the Python function statement by statement. It handles non-synchronous rotation (NSR)
//!   and is the reference the fast path is tested against.
//! * [`FieldContext`] is the fast path for NSR = 0. For a fixed point and parameter set every stress component is a
//!   single-frequency sinusoid in time, `C·cos(nt) + S·sin(nt)`, so the per-point work is done once
//!   ([`FieldContext::harmonics`]) and each time step costs a handful of multiply-adds.

use std::f64::consts::PI;
use std::fmt;

use rayon::prelude::*;

/// Europa's orbital period in seconds. Hard-coded in the Python reference as well.
pub const PERIOD_SECONDS: f64 = 306000.0;

/// Fields with at least this many points are computed on the rayon thread pool.
const PARALLEL_POINT_THRESHOLD: usize = 64;

#[derive(Clone, Debug, PartialEq)]
pub enum StressError {
    TooFewModes,
    TooFewNsrModes,
    MissingNsrLoveNumbers,
    MismatchedModes,
    /// The stress at a location (degrees west, degrees latitude) is not a number
    NotANumber { lon: f64, lat: f64 },
}

impl fmt::Display for StressError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            StressError::NotANumber { lon, lat } => {
                return write!(
                    f,
                    "the stress at lon {lon}, lat {lat} is not a number: a coordinate or a model parameter is NaN \
                     or infinite"
                );
            }
            StressError::TooFewModes => "Number of modes is disallowed",
            StressError::TooFewNsrModes => "Number of NSR modes is disallowed",
            StressError::MissingNsrLoveNumbers => "Interior has no elastic NSR Love numbers",
            StressError::MismatchedModes => "Modal strengths and Love number lists have different lengths",
        };
        f.write_str(message)
    }
}

impl std::error::Error for StressError {}

/// Interior structure. Values are those of `utils.Interior` after its unit conversions (modal strengths already
/// scaled to 1/s, NSR modal strengths already inverted).
#[derive(Clone, Debug)]
pub struct Interior {
    pub viscosity: f64,
    pub rigidity: f64,
    pub surface_gravity: f64,
    pub radius: f64,
    pub eccentricity: f64,
    pub he: f64,
    pub le: f64,
    pub modal_strengths: Vec<f64>,
    pub hv: Vec<f64>,
    pub lv: Vec<f64>,
    pub he_nsr: Option<f64>,
    pub le_nsr: Option<f64>,
    pub modal_strengths_nsr: Vec<f64>,
    pub hv_nsr: Vec<f64>,
    pub lv_nsr: Vec<f64>,
}

impl Interior {
    fn check_modes(&self) -> Result<(), StressError> {
        if self.modal_strengths.len() < 2 {
            return Err(StressError::TooFewModes);
        }
        if self.hv.len() < self.modal_strengths.len() || self.lv.len() < self.modal_strengths.len() {
            return Err(StressError::MismatchedModes);
        }
        Ok(())
    }

    fn check_nsr_modes(&self) -> Result<(f64, f64), StressError> {
        let (he, le) = match (self.he_nsr, self.le_nsr) {
            (Some(he), Some(le)) => (he, le),
            _ => return Err(StressError::MissingNsrLoveNumbers),
        };
        if self.modal_strengths_nsr.len() < 2 {
            return Err(StressError::TooFewNsrModes);
        }
        if self.hv_nsr.len() < self.modal_strengths_nsr.len() || self.lv_nsr.len() < self.modal_strengths_nsr.len() {
            return Err(StressError::MismatchedModes);
        }
        Ok((he, le))
    }
}

/// Converts the θθ, φφ and θφ stress components (Pa) into the most tensile principal stress (kPa) and the crack
/// heading (radians, the larger of the two complementary directions). Mirrors the tail of `getStress`.
#[inline]
pub fn principal(thth: f64, phph: f64, thph: f64) -> (f64, f64) {
    // Amount by which coordinates are rotated to get principal stresses
    let zeta = if thth == phph {
        PI / 2.0
    } else {
        0.5 * ((2.0 * thph) / (thth - phph)).atan()
    };

    let (sin_zeta, cos_zeta) = zeta.sin_cos();
    let sin_2zeta = (2.0 * zeta).sin();

    let sig_theta = thth * (cos_zeta * cos_zeta) + phph * (sin_zeta * sin_zeta) + thph * sin_2zeta;
    let sig_phi = thth * (sin_zeta * sin_zeta) + phph * (cos_zeta * cos_zeta) - thph * sin_2zeta;

    let sig_theta_kpa = sig_theta * 1e-3;
    let sig_phi_kpa = sig_phi * 1e-3;

    let zeta_cw = (2.0 * PI) - zeta;

    let (stress, mut heading) = if sig_theta_kpa < sig_phi_kpa {
        (sig_phi_kpa, zeta_cw)
    } else {
        (sig_theta_kpa, zeta_cw + (PI / 2.0))
    };

    let heading2 = if heading >= 2.0 * PI {
        heading -= 2.0 * PI;
        heading + PI
    } else {
        heading - PI
    };

    let big_heading = if heading > heading2 { heading } else { heading2 };

    (stress, big_heading)
}

/// Stress and heading for one location and one time step. A statement-by-statement port of
/// `StressEquations.getStress`; angles are radians, `colat` is colatitude and `lon` is east longitude.
#[allow(clippy::too_many_arguments)]
pub fn get_stress(
    interior: &Interior,
    e_in: Option<f64>,
    colat: f64,
    lon: f64,
    steps: f64,
    this_step: f64,
    oblq: f64,
    phase: f64,
    nsr_delta: f64,
) -> Result<(f64, f64), StressError> {
    let n = 2.0 * PI / PERIOD_SECONDS;
    let t = (this_step / steps) * PERIOD_SECONDS;
    let lambda = interior.rigidity / (interior.viscosity * n);
    let ecc = e_in.unwrap_or(interior.eccentricity);

    let const_a = n * t + lambda.atan();
    let const_b = 0.5 * ((n * n * interior.radius * interior.rigidity) / interior.surface_gravity)
        * (1.0 / (1.0 + lambda * lambda).sqrt());

    let (he, le) = (interior.he, interior.le);
    let obliquity_term = 4.0 * oblq.cos() * oblq.sin();

    // Elastic terms
    let ththe = {
        let beta20 = 0.75 * (3.0 * he - 10.0 * le) * (2.0 * colat).cos() + 0.75 * (he - 2.0 * le);
        let beta21 = 1.5 * (3.0 * he - 10.0 * le) * (2.0 * colat).sin();
        let beta22 = -1.5 * (3.0 * he - 10.0 * le) * (2.0 * colat).cos() + 4.5 * (he - 2.0 * le);
        const_b
            * (-6.0 * ecc * beta20 * const_a.cos()
                + ecc * beta22 * (4.0 * (2.0 * lon).sin() * const_a.sin() + 3.0 * (2.0 * lon).cos() * const_a.cos())
                + obliquity_term * beta21 * lon.cos() * (phase + const_a).sin())
    };
    let phphe = {
        let beta20 = 0.75 * (3.0 * he - 8.0 * le) * (2.0 * colat).cos() + 0.75 * (he - 4.0 * le);
        let beta21 = 1.5 * (3.0 * he - 8.0 * le) * (2.0 * colat).sin();
        let beta22 = -1.5 * (3.0 * he - 8.0 * le) * (2.0 * colat).cos() + 4.5 * (he - 4.0 * le);
        const_b
            * (-6.0 * ecc * beta20 * const_a.cos()
                + ecc * beta22 * (4.0 * (2.0 * lon).sin() * const_a.sin() + 3.0 * (2.0 * lon).cos() * const_a.cos())
                + obliquity_term * beta21 * lon.cos() * (phase + const_a).sin())
    };
    let thphe = {
        let beta21 = 3.0 * le * colat.sin();
        let beta22 = 3.0 * le * colat.cos();
        const_b
            * (2.0 * ecc * beta22 * (4.0 * (2.0 * lon).cos() * const_a.sin() - 3.0 * (2.0 * lon).sin() * const_a.cos())
                + obliquity_term * beta21 * lon.sin() * (phase + const_a).sin())
    };

    interior.check_modes()?;

    // Viscoelastic modes
    let mut ththv_sum = 0.0;
    let mut phphv_sum = 0.0;
    let mut thphv_sum = 0.0;

    for index in 0..interior.modal_strengths.len() {
        let sj = interior.modal_strengths[index];
        let hv = interior.hv[index];
        let lv = interior.lv[index];

        let amplitude = 1.0 / (1.0 + (-n / sj) * (-n / sj)).sqrt();
        let argument = n * t - (-n / sj).atan() + lambda.atan();

        let beta20 = 0.75 * (3.0 * hv - 10.0 * lv) * (2.0 * colat).cos() + 0.75 * (hv - 2.0 * lv);
        let beta21 = 1.5 * (3.0 * hv - 10.0 * lv) * (2.0 * colat).sin();
        let beta22 = -1.5 * (3.0 * hv - 10.0 * lv) * (2.0 * colat).cos() + 4.5 * (hv - 2.0 * lv);
        ththv_sum += amplitude
            * (-6.0 * ecc * beta20 * argument.cos()
                + ecc * beta22 * (4.0 * (2.0 * lon).sin() * argument.sin() + 3.0 * (2.0 * lon).cos() * argument.cos())
                + obliquity_term * beta21 * lon.cos() * (phase + argument).sin());

        let beta20 = 0.75 * (3.0 * hv - 8.0 * lv) * (2.0 * colat).cos() + 0.75 * (hv - 4.0 * lv);
        let beta21 = 1.5 * (3.0 * hv - 8.0 * lv) * (2.0 * colat).sin();
        let beta22 = -1.5 * (3.0 * hv - 8.0 * lv) * (2.0 * colat).cos() + 4.5 * (hv - 4.0 * lv);
        phphv_sum += amplitude
            * (-6.0 * ecc * beta20 * argument.cos()
                + ecc * beta22 * (4.0 * (2.0 * lon).sin() * argument.sin() + 3.0 * (2.0 * lon).cos() * argument.cos())
                + obliquity_term * beta21 * lon.cos() * (phase + argument).sin());

        let beta21 = 3.0 * lv * colat.sin();
        let beta22 = 3.0 * lv * colat.cos();
        thphv_sum += amplitude
            * (8.0 * ecc * beta22 * (2.0 * lon).cos() * argument.sin()
                - 6.0 * ecc * beta22 * (2.0 * lon).sin() * argument.cos()
                + obliquity_term * beta21 * lon.sin() * (phase + argument).sin());
    }

    let mut stress_thth = ththe + const_b * ththv_sum;
    let mut stress_phph = phphe + const_b * phphv_sum;
    let mut stress_thph = thphe + const_b * thphv_sum;

    // Non-synchronous rotation
    if nsr_delta != 0.0 {
        let (he_nsr, le_nsr) = interior.check_nsr_modes()?;

        let nsr_rate = interior.rigidity / (2.0 * interior.viscosity * nsr_delta);
        let const_a_nsr = 2.0 * nsr_rate * t + nsr_delta.atan();
        let const_b_nsr = 0.5 * ((n * n * interior.radius * interior.rigidity) / interior.surface_gravity)
            * (1.0 / (1.0 + nsr_delta * nsr_delta).sqrt());

        let alpha22_thth = -1.5 * (3.0 * he_nsr - 10.0 * le_nsr) * (2.0 * colat).cos() + 4.5 * (he_nsr - 2.0 * le_nsr);
        let ththe_nsr = const_b_nsr * alpha22_thth * (2.0 * lon + const_a_nsr).cos();

        let alpha22_phph = -1.5 * (3.0 * he_nsr - 8.0 * le_nsr) * (2.0 * colat).cos() + 4.5 * (he_nsr - 4.0 * le_nsr);
        let phphe_nsr = const_b_nsr * alpha22_phph * (2.0 * lon + const_a_nsr).cos();

        let alpha22_thph = 3.0 * le_nsr * colat.cos();
        let thphe_nsr = -2.0 * const_b_nsr * alpha22_thph * (2.0 * lon + const_a_nsr).sin();

        let mut ththv_nsr_sum = 0.0;
        let mut phphv_nsr_sum = 0.0;
        let mut thphv_nsr_sum = 0.0;

        for index in 0..interior.modal_strengths_nsr.len() {
            let sj = interior.modal_strengths_nsr[index];
            let hv = interior.hv_nsr[index];
            let lv = interior.lv_nsr[index];

            let ratio = -2.0 * nsr_rate / sj;
            let amplitude = 1.0 / (1.0 + ratio * ratio).sqrt();
            let argument = 2.0 * lon + const_a_nsr - ratio.atan();

            let alpha22 = -1.5 * (3.0 * hv - 10.0 * lv) * (2.0 * colat).cos() + 4.5 * (hv - 2.0 * lv);
            ththv_nsr_sum += amplitude * alpha22 * argument.cos();

            let alpha22 = -1.5 * (3.0 * hv - 8.0 * lv) * (2.0 * colat).cos() + 4.5 * (hv - 4.0 * lv);
            phphv_nsr_sum += amplitude * alpha22 * argument.cos();

            let alpha22 = 3.0 * lv * colat.cos();
            thphv_nsr_sum += -2.0 * amplitude * alpha22 * argument.sin();
        }

        stress_thth += ththe_nsr + const_b_nsr * ththv_nsr_sum;
        stress_phph += phphe_nsr + const_b_nsr * phphv_nsr_sum;
        stress_thph += thphe_nsr + const_b_nsr * thphv_nsr_sum;
    }

    Ok(principal(stress_thth, stress_phph, stress_thph))
}

/// Parameters that are shared by every point of a stress field.
#[derive(Clone, Copy, Debug)]
pub struct FieldParams {
    /// Spin pole direction in degrees
    pub phase_deg: f64,
    pub eccentricity: f64,
    pub obliquity_rad: f64,
    pub nsr_rad: f64,
    /// Number of time steps across one orbit
    pub steps: usize,
}

/// One term of the diurnal stress (the elastic response or one viscoelastic mode) with everything that does not
/// depend on location folded in.
#[derive(Clone, Copy, Debug)]
struct ModeTerm {
    amplitude: f64,
    /// 3h - 10l and h - 2l (θθ), 3h - 8l and h - 4l (φφ), and l (θφ)
    p_thth: f64,
    q_thth: f64,
    p_phph: f64,
    q_phph: f64,
    l: f64,
    /// cos and sin of the term's phase lag δ, and of (phase + δ)
    cos_lag: f64,
    sin_lag: f64,
    cos_phase_lag: f64,
    sin_phase_lag: f64,
}

/// `C·cos(nt) + S·sin(nt)` coefficients of the θθ, φφ and θφ stress components (Pa) at one location.
#[derive(Clone, Copy, Debug, Default)]
pub struct Harmonics {
    pub cos: [f64; 3],
    pub sin: [f64; 3],
}

impl Harmonics {
    /// False when a coordinate or a model parameter that went into the coefficients was NaN or infinite.
    #[inline]
    pub fn is_finite(&self) -> bool {
        self.cos.iter().chain(&self.sin).all(|value| value.is_finite())
    }

    /// The θθ, φφ and θφ components at the time step whose `cos(nt)` and `sin(nt)` are given.
    #[inline(always)]
    pub fn components(&self, cos_nt: f64, sin_nt: f64) -> (f64, f64, f64) {
        (
            self.cos[0] * cos_nt + self.sin[0] * sin_nt,
            self.cos[1] * cos_nt + self.sin[1] * sin_nt,
            self.cos[2] * cos_nt + self.sin[2] * sin_nt,
        )
    }

    /// Stress (kPa) and heading (radians) at one time step.
    #[inline]
    pub fn stress_at(&self, table: &TimeTable, step: usize) -> (f64, f64) {
        let (thth, phph, thph) = self.components(table.cos_nt[step], table.sin_nt[step]);
        principal(thth, phph, thph)
    }
}

/// cos(nt) and sin(nt) for each time step of one orbit. Depends only on the number of steps, so one table serves
/// every parameter set.
#[derive(Clone, Debug)]
pub struct TimeTable {
    pub cos_nt: Vec<f64>,
    pub sin_nt: Vec<f64>,
}

impl TimeTable {
    pub fn new(steps: usize) -> Self {
        let n = 2.0 * PI / PERIOD_SECONDS;
        let mut cos_nt = Vec::with_capacity(steps);
        let mut sin_nt = Vec::with_capacity(steps);
        for step in 0..steps {
            let t = (step as f64 / steps as f64) * PERIOD_SECONDS;
            let (sin, cos) = (n * t).sin_cos();
            cos_nt.push(cos);
            sin_nt.push(sin);
        }

        TimeTable { cos_nt, sin_nt }
    }

    pub fn steps(&self) -> usize {
        self.cos_nt.len()
    }
}

/// Precomputed, location-independent state for evaluating diurnal stresses (NSR = 0) at many points.
#[derive(Clone, Debug)]
pub struct FieldContext {
    terms: Vec<ModeTerm>,
    eccentricity: f64,
    obliquity_term: f64,
}

impl FieldContext {
    pub fn new(interior: &Interior, params: &FieldParams) -> Result<Self, StressError> {
        interior.check_modes()?;

        let n = 2.0 * PI / PERIOD_SECONDS;
        let lambda = interior.rigidity / (interior.viscosity * n);
        let const_b = 0.5 * ((n * n * interior.radius * interior.rigidity) / interior.surface_gravity)
            * (1.0 / (1.0 + lambda * lambda).sqrt());
        let phase = params.phase_deg.to_radians();

        let term = |amplitude: f64, lag: f64, h: f64, l: f64| ModeTerm {
            amplitude,
            p_thth: 3.0 * h - 10.0 * l,
            q_thth: h - 2.0 * l,
            p_phph: 3.0 * h - 8.0 * l,
            q_phph: h - 4.0 * l,
            l,
            cos_lag: lag.cos(),
            sin_lag: lag.sin(),
            cos_phase_lag: (phase + lag).cos(),
            sin_phase_lag: (phase + lag).sin(),
        };

        let mut terms = Vec::with_capacity(interior.modal_strengths.len() + 1);
        terms.push(term(const_b, lambda.atan(), interior.he, interior.le));
        for index in 0..interior.modal_strengths.len() {
            let sj = interior.modal_strengths[index];
            let amplitude = const_b * (1.0 / (1.0 + (-n / sj) * (-n / sj)).sqrt());
            let lag = -(-n / sj).atan() + lambda.atan();
            terms.push(term(amplitude, lag, interior.hv[index], interior.lv[index]));
        }

        Ok(FieldContext {
            terms,
            eccentricity: params.eccentricity,
            obliquity_term: 4.0 * params.obliquity_rad.cos() * params.obliquity_rad.sin(),
        })
    }

    /// Harmonic coefficients at a location given in degrees latitude and degrees west longitude.
    pub fn harmonics(&self, lon_deg_west: f64, lat_deg: f64) -> Harmonics {
        let colat = (90.0 - lat_deg).to_radians();
        let lon = (360.0 - lon_deg_west).to_radians();

        let (sin_colat, cos_colat) = colat.sin_cos();
        let (sin_2colat, cos_2colat) = (2.0 * colat).sin_cos();
        let (sin_lon, cos_lon) = lon.sin_cos();
        let (sin_2lon, cos_2lon) = (2.0 * lon).sin_cos();

        let e = self.eccentricity;
        let k = self.obliquity_term;
        let mut harmonics = Harmonics::default();

        for term in &self.terms {
            // Each component is amplitude * (a·cos(nt + δ) + b·sin(nt + δ) + c·sin(phase + nt + δ))
            let mut add = |component: usize, a: f64, b: f64, c: f64| {
                harmonics.cos[component] +=
                    term.amplitude * (a * term.cos_lag + b * term.sin_lag + c * term.sin_phase_lag);
                harmonics.sin[component] +=
                    term.amplitude * (-a * term.sin_lag + b * term.cos_lag + c * term.cos_phase_lag);
            };

            // θθ
            let beta20 = 0.75 * term.p_thth * cos_2colat + 0.75 * term.q_thth;
            let beta21 = 1.5 * term.p_thth * sin_2colat;
            let beta22 = -1.5 * term.p_thth * cos_2colat + 4.5 * term.q_thth;
            add(
                0,
                -6.0 * e * beta20 + 3.0 * e * beta22 * cos_2lon,
                4.0 * e * beta22 * sin_2lon,
                k * beta21 * cos_lon,
            );

            // φφ
            let beta20 = 0.75 * term.p_phph * cos_2colat + 0.75 * term.q_phph;
            let beta21 = 1.5 * term.p_phph * sin_2colat;
            let beta22 = -1.5 * term.p_phph * cos_2colat + 4.5 * term.q_phph;
            add(
                1,
                -6.0 * e * beta20 + 3.0 * e * beta22 * cos_2lon,
                4.0 * e * beta22 * sin_2lon,
                k * beta21 * cos_lon,
            );

            // θφ
            let beta21 = 3.0 * term.l * sin_colat;
            let beta22 = 3.0 * term.l * cos_colat;
            add(
                2,
                -6.0 * e * beta22 * sin_2lon,
                8.0 * e * beta22 * cos_2lon,
                k * beta21 * sin_lon,
            );
        }

        harmonics
    }

    /// Stress (kPa) and heading (radians) at one location and time step.
    #[inline]
    pub fn stress_at(&self, harmonics: &Harmonics, table: &TimeTable, step: usize) -> (f64, f64) {
        harmonics.stress_at(table, step)
    }
}

/// A stress field in the column layout of `StressTools.build_simon_stress_field`: one row per point and time step,
/// ordered by latitude, longitude and time.
#[derive(Clone, Debug, Default)]
pub struct StressField {
    pub lon: Vec<f64>,
    pub lat: Vec<f64>,
    /// Most tensile principal stress in kPa
    pub stress: Vec<f64>,
    /// Crack heading in degrees
    pub heading: Vec<f64>,
    pub heading_category: Vec<f64>,
    pub delta_stress: Vec<f64>,
    pub time: Vec<i64>,
}

/// Rounds `value` to the nearest multiple of `base`, with halves going to the even multiple (Python's `round`).
#[inline]
pub fn round_heading(value: f64, base: f64) -> f64 {
    base * (value / base).round_ties_even()
}

/// Computes the stress over one orbit at single locations, for one set of field parameters.
pub struct FieldSeries<'a> {
    interior: &'a Interior,
    params: FieldParams,
    table: TimeTable,
    /// The harmonic fast path, which covers the diurnal stress only; `None` uses the scalar equations
    context: Option<FieldContext>,
}

impl<'a> FieldSeries<'a> {
    pub fn new(interior: &'a Interior, params: &FieldParams) -> Result<Self, StressError> {
        let context = if params.nsr_rad == 0.0 {
            Some(FieldContext::new(interior, params)?)
        } else {
            interior.check_modes()?;
            interior.check_nsr_modes()?;
            None
        };

        Ok(FieldSeries { interior, params: *params, table: TimeTable::new(params.steps), context })
    }

    pub fn steps(&self) -> usize {
        self.params.steps
    }

    /// Fills `stress` (kPa) and `heading` (degrees) for every time step at one location. A heading that is not a
    /// number is an error, as it is in the Python code (which fails when it rounds the heading).
    pub fn fill(
        &self,
        lon_deg_west: f64,
        lat_deg: f64,
        stress: &mut [f64],
        heading: &mut [f64],
    ) -> Result<(), StressError> {
        let params = &self.params;

        match &self.context {
            Some(context) => {
                let harmonics = context.harmonics(lon_deg_west, lat_deg);
                for step in 0..params.steps {
                    let (value, direction) = harmonics.stress_at(&self.table, step);
                    stress[step] = value;
                    heading[step] = direction.to_degrees();
                }
            }
            None => {
                let colat = (90.0 - lat_deg).to_radians();
                let lon = (360.0 - lon_deg_west).to_radians();
                for step in 0..params.steps {
                    let (value, direction) = get_stress(
                        self.interior,
                        Some(params.eccentricity),
                        colat,
                        lon,
                        params.steps as f64,
                        step as f64,
                        params.obliquity_rad,
                        params.phase_deg.to_radians(),
                        params.nsr_rad,
                    )?;
                    stress[step] = value;
                    heading[step] = direction.to_degrees();
                }
            }
        }

        if heading.iter().any(|direction| direction.is_nan()) {
            return Err(StressError::NotANumber { lon: lon_deg_west, lat: lat_deg });
        }

        Ok(())
    }
}

/// The order in which a stress field lists its locations: by latitude, then by longitude. Python sorts the finished
/// frame by lat, lon and time; ordering the locations first gives the same rows.
pub fn field_order(lon: &[f64], lat: &[f64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..lon.len()).collect();
    order.sort_by(|&a, &b| lat[a].total_cmp(&lat[b]).then(lon[a].total_cmp(&lon[b])));
    order
}

/// Tidal stress at every location over one full orbit. `lon` is degrees west and `lat` degrees latitude.
pub fn stress_field(
    interior: &Interior,
    lon: &[f64],
    lat: &[f64],
    params: &FieldParams,
    tolerance: f64,
) -> Result<StressField, StressError> {
    assert_eq!(lon.len(), lat.len(), "lon and lat must have the same length");

    let steps = params.steps;
    let points = lon.len();

    let series = FieldSeries::new(interior, params)?;
    let order = field_order(lon, lat);

    let rows = points * steps;
    let mut field = StressField {
        lon: vec![0.0; rows],
        lat: vec![0.0; rows],
        stress: vec![0.0; rows],
        heading: vec![0.0; rows],
        heading_category: vec![0.0; rows],
        delta_stress: vec![0.0; rows],
        time: vec![0; rows],
    };

    if rows == 0 {
        return Ok(field);
    }

    #[allow(clippy::type_complexity)]
    let fill = |(position, (stress, (heading, (category, delta)))): (
        usize,
        (&mut [f64], (&mut [f64], (&mut [f64], &mut [f64]))),
    )|
     -> Result<(), StressError> {
        let point = order[position];
        series.fill(lon[point], lat[point], stress, heading)?;

        for step in 0..steps {
            category[step] = round_heading(heading[step], tolerance);
            let previous = if step == 0 { steps - 1 } else { step - 1 };
            delta[step] = stress[step] - stress[previous];
        }

        Ok(())
    };

    if points >= PARALLEL_POINT_THRESHOLD {
        field
            .stress
            .par_chunks_mut(steps)
            .zip(
                field
                    .heading
                    .par_chunks_mut(steps)
                    .zip(field.heading_category.par_chunks_mut(steps).zip(field.delta_stress.par_chunks_mut(steps))),
            )
            .enumerate()
            .try_for_each(fill)?;
    } else {
        field
            .stress
            .chunks_mut(steps)
            .zip(
                field
                    .heading
                    .chunks_mut(steps)
                    .zip(field.heading_category.chunks_mut(steps).zip(field.delta_stress.chunks_mut(steps))),
            )
            .enumerate()
            .try_for_each(fill)?;
    }

    for (position, &point) in order.iter().enumerate() {
        let start = position * steps;
        field.lon[start..start + steps].fill(lon[point]);
        field.lat[start..start + steps].fill(lat[point]);
        for step in 0..steps {
            field.time[start + step] = step as i64;
        }
    }

    Ok(field)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// interior1.yml after the conversions done by `utils.Interior`
    pub(crate) fn interior1() -> Interior {
        let k_year = 1.0 / 3.156e10;
        Interior {
            viscosity: 1.0e21,
            rigidity: 3.487e9,
            surface_gravity: 1.313,
            radius: 1562.0e3,
            eccentricity: 0.01,
            he: 1.15106,
            le: 0.308014,
            modal_strengths: [-1.081e-1, -3.23708e-1, -4.49843e-1, -3.44856, -1.82043e5, -1.02489e6]
                .iter()
                .map(|value| k_year * value)
                .collect(),
            hv: vec![3.69312e-2, 1.38303e-3, 5.17520e-2, 7.16927e-1, 7.19007e-5, 8.49126e-2],
            lv: vec![1.00431e-2, 2.35498e-4, 1.40299e-2, 1.94722e-1, 6.00150e-3, 2.26341e-2],
            he_nsr: Some(1.90474),
            le_nsr: Some(0.509593),
            modal_strengths_nsr: [3.37991e6, 1.1289e6, 2.00708, 0.359672].iter().map(|value| 1.0 / value).collect(),
            hv_nsr: vec![0.0382668, 0.00204669, 0.000668372, 0.159271],
            lv_nsr: vec![0.0104063, 0.000385665, 0.00968342, 0.0424533],
        }
    }

    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        let scale = expected.abs().max(1.0);
        assert!(
            (actual - expected).abs() <= tolerance * scale,
            "expected {expected}, got {actual} (difference {})",
            (actual - expected).abs()
        );
    }

    #[test]
    fn fast_path_matches_scalar_port() {
        let interior = interior1();

        for &(phase_deg, obliquity_deg) in &[(0.0, 0.1), (144.0, 0.7), (271.5, 1.0)] {
            let params = FieldParams {
                phase_deg,
                eccentricity: 0.01,
                obliquity_rad: f64::to_radians(obliquity_deg),
                nsr_rad: 0.0,
                steps: 360,
            };
            let context = FieldContext::new(&interior, &params).unwrap();
            let table = TimeTable::new(params.steps);

            for lat_index in 0..17 {
                for lon_index in 0..24 {
                    let lat = -80.0 + 10.0 * lat_index as f64;
                    let lon = 3.0 + 15.0 * lon_index as f64;
                    let harmonics = context.harmonics(lon, lat);

                    for step in (0..360).step_by(7) {
                        let (stress, heading) = context.stress_at(&harmonics, &table, step);
                        let (expected_stress, expected_heading) = get_stress(
                            &interior,
                            Some(0.01),
                            (90.0 - lat).to_radians(),
                            (360.0 - lon).to_radians(),
                            360.0,
                            step as f64,
                            params.obliquity_rad,
                            phase_deg.to_radians(),
                            0.0,
                        )
                        .unwrap();

                        assert_close(stress, expected_stress, 1e-11);
                        assert_close(heading, expected_heading, 1e-9);
                    }
                }
            }
        }
    }

    #[test]
    fn field_rows_are_ordered_by_lat_lon_time() {
        let interior = interior1();
        let params =
            FieldParams { phase_deg: 10.0, eccentricity: 0.01, obliquity_rad: 0.01, nsr_rad: 0.0, steps: 4 };
        let field = stress_field(&interior, &[30.0, 10.0, 20.0], &[5.0, 5.0, -5.0], &params, 1.0).unwrap();

        assert_eq!(field.lat, [-5.0; 4].iter().chain([5.0; 8].iter()).copied().collect::<Vec<_>>());
        assert_eq!(&field.lon[..4], &[20.0; 4]);
        assert_eq!(&field.lon[4..8], &[10.0; 4]);
        assert_eq!(&field.lon[8..], &[30.0; 4]);
        assert_eq!(field.time, [0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3]);
        // The change at step 0 wraps round from the last step
        assert_close(field.delta_stress[0], field.stress[0] - field.stress[3], 1e-12);
    }

    #[test]
    fn heading_rounds_half_to_even() {
        assert_eq!(round_heading(180.5, 1.0), 180.0);
        assert_eq!(round_heading(181.5, 1.0), 182.0);
        assert_eq!(round_heading(181.25, 0.5), 181.0);
    }

    #[test]
    fn too_few_modes_is_an_error() {
        let mut interior = interior1();
        interior.modal_strengths.truncate(1);
        let params =
            FieldParams { phase_deg: 0.0, eccentricity: 0.01, obliquity_rad: 0.01, nsr_rad: 0.0, steps: 360 };

        assert_eq!(FieldContext::new(&interior, &params).unwrap_err(), StressError::TooFewModes);
        assert_eq!(
            get_stress(&interior, None, 1.0, 1.0, 360.0, 0.0, 0.01, 0.0, 0.0).unwrap_err(),
            StressError::TooFewModes
        );
    }
    #[test]
    fn field_with_a_heading_that_is_not_a_number_is_an_error() {
        let interior = interior1();
        let params = FieldParams { phase_deg: 100.0, eccentricity: 0.01, obliquity_rad: 0.01, nsr_rad: 0.0, steps: 360 };

        for bad in [f64::NAN, f64::INFINITY] {
            let error = stress_field(&interior, &[200.0, bad], &[10.0, 20.0], &params, 1.0).unwrap_err();
            assert!(matches!(error, StressError::NotANumber { lat, .. } if lat == 20.0));
            assert!(stress_field(&interior, &[200.0, 210.0], &[10.0, bad], &params, 1.0).is_err());

            for nsr_rad in [0.0, 0.2] {
                let bad_phase = FieldParams { phase_deg: bad, nsr_rad, ..params };
                assert!(stress_field(&interior, &[200.0], &[10.0], &bad_phase, 1.0).is_err());
            }
        }

        let message = stress_field(&interior, &[f64::NAN], &[20.0], &params, 1.0).unwrap_err().to_string();
        assert!(message.starts_with("the stress at lon NaN, lat 20 is not a number"), "{message}");
    }
}
