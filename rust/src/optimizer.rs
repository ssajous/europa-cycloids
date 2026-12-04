//! The Adam optimizer loop, full-curve rescoring of its best iterations, and ranking of fits. A port of
//! `fitting.Adam.minimize` and `fitting.rank_fits_on_full_curve`.

use std::cmp::Ordering;

use crate::matching::{Curve, Evaluator, FitError, ModelParams};
use crate::rng::Rng;
use crate::stress::Interior;

/// Adam step-size settings. The step at iteration t is `alpha / sqrt(1 + decay * t)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Adam {
    pub alpha: f64,
    pub beta1: f64,
    pub beta2: f64,
    pub epsilon: f64,
    pub decay: f64,
}

impl Default for Adam {
    fn default() -> Self {
        Adam { alpha: 1e-3, beta1: 0.9, beta2: 0.999, epsilon: 1e-8, decay: 0.0 }
    }
}

/// What happens to a parameter that leaves its range after a step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Constraint {
    pub min_value: Option<f64>,
    pub max_value: Option<f64>,
    /// Re-enter from the other end of the range (needs both limits)
    pub wrap: bool,
    /// Jump to a random place in the range (needs both limits)
    pub unstick: bool,
}

/// Applies the constraints in place. A parameter without a constraint is left alone.
pub fn adjust_parameters(params: &mut [f64], constraints: &[Constraint], rng: &mut Rng) {
    for (index, value) in params.iter_mut().enumerate() {
        let constraint = constraints.get(index).copied().unwrap_or_default();

        match (constraint.min_value, constraint.max_value) {
            (Some(min), Some(max)) if constraint.wrap => {
                if *value > max {
                    *value = min + (*value - max);
                } else if *value < min {
                    *value = max - (min - *value);
                }
            }
            (Some(min), Some(max)) if constraint.unstick => {
                if *value > max || *value < min {
                    *value = rng.uniform() * (max - min) + min;
                }
            }
            (min, max) => {
                if max.is_some_and(|max| *value > max) {
                    *value = max.unwrap();
                } else if min.is_some_and(|min| *value < min) {
                    *value = min.unwrap();
                }
            }
        }
    }
}

/// When the loop stops.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StopRules {
    /// Stop once the batch loss is no longer above this. A NaN loss also stops the loop.
    pub threshold: f64,
    pub max_iterations: usize,
    /// Stop when the windowed average loss has not improved for this many iterations; `None` disables the check
    pub patience: Option<usize>,
    /// Number of most recent losses averaged for the patience check (0 averages them all)
    pub loss_window: usize,
    /// Fractional drop of the windowed average that counts as an improvement
    pub min_improvement: f64,
}

/// What the loop visited: one loss and one parameter row per iteration.
#[derive(Clone, Debug, PartialEq)]
pub struct Trajectory {
    pub losses: Vec<f64>,
    /// The parameters each loss was measured at, `width` values per iteration
    pub params: Vec<f64>,
    pub width: usize,
    /// Loss of the last iteration (100 when the loop never ran)
    pub final_loss: f64,
    /// Parameters of the last iteration (zeros when the loop never ran)
    pub final_params: Vec<f64>,
}

impl Trajectory {
    pub fn iterations(&self) -> usize {
        self.losses.len()
    }

    pub fn params_at(&self, iteration: usize) -> &[f64] {
        &self.params[iteration * self.width..(iteration + 1) * self.width]
    }
}

/// Mean of the values that are not NaN; NaN when there are none.
fn nan_mean(values: &[f64]) -> f64 {
    let (sum, count) =
        values.iter().filter(|value| !value.is_nan()).fold((0.0, 0usize), |(sum, count), value| (sum + value, count + 1));

    if count == 0 {
        f64::NAN
    } else {
        sum / count as f64
    }
}

/// Runs the Adam loop. `objective` gets the iteration number (from 0), the current parameters and the random number
/// generator, and returns the loss and its gradient.
pub fn descend<E>(
    adam: &Adam,
    start: &[f64],
    constraints: &[Constraint],
    rules: &StopRules,
    rng: &mut Rng,
    mut objective: impl FnMut(usize, &[f64], &mut Rng) -> Result<(f64, Vec<f64>), E>,
) -> Result<Trajectory, E> {
    let width = start.len();
    let mut params = start.to_vec();
    let mut old_params = vec![0.0; width];
    let mut moment = vec![0.0; width];
    let mut raw_moment = vec![0.0; width];

    let mut losses = Vec::new();
    let mut visited = Vec::new();

    let mut best_average_loss = f64::INFINITY;
    let mut stale_iterations = 0usize;

    let mut loss = 100.0;
    let mut time = 1usize;
    while loss > rules.threshold && time < rules.max_iterations.saturating_add(1) {
        let (batch_loss, gradient) = objective(time - 1, &params, rng)?;
        loss = batch_loss;
        losses.push(loss);
        visited.extend_from_slice(&params);

        let step = time as f64;
        let alpha = adam.alpha / (1.0 + adam.decay * step).sqrt();
        let learning_rate = alpha * ((1.0 - adam.beta2.powf(step)).sqrt() / (1.0 - adam.beta1.powf(step)));

        old_params.copy_from_slice(&params);
        for index in 0..width {
            moment[index] = adam.beta1 * moment[index] + (1.0 - adam.beta1) * gradient[index];
            raw_moment[index] = adam.beta2 * raw_moment[index] + (1.0 - adam.beta2) * (gradient[index] * gradient[index]);

            params[index] -= learning_rate * moment[index] / (raw_moment[index].sqrt() + adam.epsilon);
        }

        adjust_parameters(&mut params, constraints, rng);

        time += 1;

        if let Some(patience) = rules.patience {
            if losses.len() >= rules.loss_window {
                let window = if rules.loss_window == 0 { 0 } else { losses.len() - rules.loss_window };
                let average_loss = nan_mean(&losses[window..]);

                if average_loss < best_average_loss * (1.0 - rules.min_improvement) {
                    best_average_loss = average_loss;
                    stale_iterations = 0;
                } else {
                    stale_iterations += 1;
                }

                if stale_iterations >= patience {
                    break;
                }
            }
        }
    }

    Ok(Trajectory { losses, params: visited, width, final_loss: loss, final_params: old_params })
}

/// Settings of one fit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitOptions {
    /// Number of points drawn (without replacement) for each iteration
    pub batch_size: usize,
    /// Step, in normalized units, of the central finite-difference gradient
    pub gradient_step: f64,
    /// When set, the best case is chosen by re-scoring this many lowest batch losses (plus the last iteration) on
    /// the whole curve. Otherwise the best case is the lowest batch loss.
    pub rescore_count: Option<usize>,
    pub rules: StopRules,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    pub loss: f64,
    pub parameters: Vec<f64>,
    /// The batch loss of the iteration, present when `loss` is a whole-curve loss
    pub batch_loss: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    pub trajectory: Trajectory,
    pub best: Case,
    pub last: Case,
}

/// Orders losses from low to high with NaN last.
fn nan_last(left: f64, right: f64) -> Ordering {
    match (left.is_nan(), right.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (false, false) => left.partial_cmp(&right).unwrap_or(Ordering::Equal),
    }
}

/// Fits normalized parameters (phase, obliquity and optionally longitude) to a curve.
///
/// Batches are drawn with a generator seeded by `seed`, unless `batch_rows` gives the rows of the curve to use at
/// each iteration.
#[allow(clippy::too_many_arguments)]
pub fn minimize(
    interior: &Interior,
    curve: &Curve,
    start: &[f64],
    constraints: &[Constraint],
    adam: &Adam,
    options: &FitOptions,
    seed: u64,
    batch_rows: Option<&[Vec<usize>]>,
) -> Result<Fit, FitError> {
    minimize_unless(interior, curve, start, constraints, adam, options, seed, batch_rows, &|| false)
}

/// [`minimize`] that can be stopped: `interrupted` is asked before every iteration, and a fit it answers `true` to
/// ends with [`FitError::Interrupted`].
#[allow(clippy::too_many_arguments)]
pub fn minimize_unless(
    interior: &Interior,
    curve: &Curve,
    start: &[f64],
    constraints: &[Constraint],
    adam: &Adam,
    options: &FitOptions,
    seed: u64,
    batch_rows: Option<&[Vec<usize>]>,
    interrupted: &dyn Fn() -> bool,
) -> Result<Fit, FitError> {
    ModelParams::from_normalized(start)?;

    match batch_rows {
        Some(batches) => {
            if let Some(row) = batches.iter().flatten().find(|&&row| row >= curve.len()) {
                return Err(FitError::BatchIndices(format!(
                    "batch_indices refers to row {row} but the curve has {} points",
                    curve.len()
                )));
            }
        }
        None => {
            if options.batch_size > curve.len() {
                return Err(FitError::BatchSize { batch_size: options.batch_size, points: curve.len() });
            }
        }
    }

    let evaluator = Evaluator::new(interior);
    let cusps = curve.cusps();

    let mut pool: Vec<usize> = (0..curve.len()).collect();
    let mut batch = Curve::default();
    let mut rng = Rng::new(seed);

    let trajectory = descend(adam, start, constraints, &options.rules, &mut rng, |iteration, params, rng| {
        if interrupted() {
            return Err(FitError::Interrupted);
        }

        let rows: &[usize] = match batch_rows {
            Some(batches) => batches.get(iteration).ok_or_else(|| {
                FitError::BatchIndices(format!(
                    "batch_indices has {} rows but the fit reached iteration {}",
                    batches.len(),
                    iteration + 1
                ))
            })?,
            None => {
                rng.sample_to_front(&mut pool, options.batch_size);
                &pool[..options.batch_size]
            }
        };
        curve.select_into(rows, &mut batch);

        let (loss, gradient, _) = evaluator.loss_and_gradient(&batch, &cusps, params, options.gradient_step)?;
        Ok::<_, FitError>((loss, gradient))
    })?;

    // The lowest batch loss; the first one on a tie
    let mut best = Case { loss: f64::INFINITY, parameters: start.to_vec(), batch_loss: None };
    for (iteration, &loss) in trajectory.losses.iter().enumerate() {
        if loss < best.loss {
            best = Case { loss, parameters: trajectory.params_at(iteration).to_vec(), batch_loss: None };
        }
    }

    if let (Some(count), true) = (options.rescore_count, trajectory.iterations() > 0) {
        let mut candidates: Vec<usize> = (0..trajectory.iterations()).collect();
        candidates.sort_by(|&left, &right| nan_last(trajectory.losses[left], trajectory.losses[right]));
        candidates.truncate(count);
        candidates.push(trajectory.iterations() - 1);

        let rows: Vec<Vec<f64>> = candidates.iter().map(|&iteration| trajectory.params_at(iteration).to_vec()).collect();
        let full_losses = evaluator.full_curve_losses(curve, &rows)?;

        for ((&iteration, parameters), full_loss) in candidates.iter().zip(rows).zip(full_losses) {
            if !full_loss.is_nan() && (best.batch_loss.is_none() || full_loss < best.loss) {
                best = Case { loss: full_loss, parameters, batch_loss: Some(trajectory.losses[iteration]) };
            }
        }
    }

    let last = Case { loss: trajectory.final_loss, parameters: trajectory.final_params.clone(), batch_loss: None };

    Ok(Fit { trajectory, best, last })
}

/// Largest absolute difference between two parameter rows; NaN if any difference is NaN.
fn separation(left: &[f64], right: &[f64]) -> f64 {
    let mut largest = f64::NEG_INFINITY;
    for (a, b) in left.iter().zip(right) {
        let difference = (a - b).abs();
        if difference.is_nan() {
            return f64::NAN;
        }
        largest = largest.max(difference);
    }
    largest
}

/// Picks the candidate rows of `history` for re-scoring: lowest loss first, skipping NaN losses and rows closer than
/// `min_separation` (in every parameter) to one already picked. Each history row is a loss followed by parameters.
pub fn select_candidates(history: &[Vec<f64>], candidates: usize, min_separation: f64) -> Vec<&[f64]> {
    let mut rows: Vec<&Vec<f64>> = history.iter().filter(|row| !row[0].is_nan()).collect();
    rows.sort_by(|left, right| nan_last(left[0], right[0]));

    let mut selected: Vec<&[f64]> = Vec::new();
    for row in rows {
        if selected.len() >= candidates {
            break;
        }
        if selected.iter().all(|other| separation(&row[1..], other) >= min_separation) {
            selected.push(&row[1..]);
        }
    }

    selected
}

/// Re-ranks optimizer iterations by their loss on the whole curve. Returns rows of loss followed by parameters,
/// lowest loss first; candidates whose whole-curve loss is NaN are dropped.
pub fn rank_fits(
    interior: &Interior,
    curve: &Curve,
    history: &[Vec<f64>],
    candidates: usize,
    min_separation: f64,
) -> Result<Vec<Vec<f64>>, FitError> {
    let selected: Vec<Vec<f64>> =
        select_candidates(history, candidates, min_separation).into_iter().map(<[f64]>::to_vec).collect();
    let losses = Evaluator::new(interior).full_curve_losses(curve, &selected)?;

    let mut scored: Vec<Vec<f64>> = losses
        .into_iter()
        .zip(selected)
        .filter(|(loss, _)| !loss.is_nan())
        .map(|(loss, parameters)| {
            let mut row = Vec::with_capacity(parameters.len() + 1);
            row.push(loss);
            row.extend(parameters);
            row
        })
        .collect();
    scored.sort_by(|left, right| nan_last(left[0], right[0]));

    Ok(scored)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stress::tests::interior1;

    const NO_LIMITS: [Constraint; 3] = [Constraint { min_value: None, max_value: None, wrap: false, unstick: false }; 3];

    fn rules(max_iterations: usize) -> StopRules {
        StopRules { threshold: 0.01, max_iterations, patience: None, loss_window: 50, min_improvement: 0.01 }
    }

    fn limits(min: f64, max: f64) -> Constraint {
        Constraint { min_value: Some(min), max_value: Some(max), wrap: false, unstick: false }
    }

    /// Distance from (0.3, 0.8), with its gradient.
    fn bowl(_: usize, params: &[f64], _: &mut Rng) -> Result<(f64, Vec<f64>), ()> {
        let (dx, dy) = (params[0] - 0.3, params[1] - 0.8);
        let distance = (dx * dx + dy * dy).sqrt();
        Ok((distance, vec![dx / distance, dy / distance]))
    }

    #[test]
    fn wrap_reenters_from_the_other_end() {
        let wrap = Constraint { wrap: true, ..limits(0.0, 1.0) };
        let mut params = [1.25, -0.25, 0.5];
        adjust_parameters(&mut params, &[wrap; 3], &mut Rng::new(1));
        assert_eq!(params, [0.25, 0.75, 0.5]);
    }

    #[test]
    fn limits_clamp() {
        let mut params = [1.25, -0.25, 0.5];
        adjust_parameters(&mut params, &[limits(0.0, 1.0); 3], &mut Rng::new(1));
        assert_eq!(params, [1.0, 0.0, 0.5]);
    }

    #[test]
    fn one_sided_limits_clamp_even_when_wrap_is_requested() {
        let only_max = Constraint { min_value: None, max_value: Some(1.0), wrap: true, unstick: true };
        let only_min = Constraint { min_value: Some(0.0), max_value: None, wrap: true, unstick: true };
        let mut params = [1.25, -0.25];
        adjust_parameters(&mut params, &[only_max, only_min], &mut Rng::new(1));
        assert_eq!(params, [1.0, 0.0]);
    }

    #[test]
    fn unstick_redraws_inside_the_range() {
        let unstick = Constraint { unstick: true, ..limits(0.2, 0.4) };
        let mut params = [0.9, 0.1, 0.3];
        adjust_parameters(&mut params, &[unstick; 3], &mut Rng::new(1));

        assert!((0.2..=0.4).contains(&params[0]) && (0.2..=0.4).contains(&params[1]));
        assert_ne!(params[0], params[1]);
        assert_eq!(params[2], 0.3);
    }

    #[test]
    fn parameters_without_a_constraint_are_left_alone() {
        let mut params = [5.0, -5.0];
        adjust_parameters(&mut params, &[Constraint::default()], &mut Rng::new(1));
        assert_eq!(params, [5.0, -5.0]);
    }

    #[test]
    fn first_row_is_the_start_and_the_first_step_is_alpha() {
        let adam = Adam { alpha: 0.05, decay: 0.05, ..Adam::default() };
        let trajectory = descend(&adam, &[0.9, 0.8], &NO_LIMITS, &rules(2), &mut Rng::new(1), bowl).unwrap();

        assert_eq!(trajectory.iterations(), 2);
        assert_eq!(trajectory.params_at(0), [0.9, 0.8]);
        // Adam's first step has the size of the step length, whatever the size of the gradient
        let step = 0.05 / (1.05f64).sqrt();
        assert!((trajectory.params_at(1)[0] - (0.9 - step)).abs() < 1e-6);
        assert_eq!(trajectory.final_params, trajectory.params_at(1));
        assert_eq!(trajectory.final_loss, trajectory.losses[1]);
    }

    #[test]
    fn descends_to_the_minimum_and_stops_at_the_threshold() {
        let adam = Adam { alpha: 0.05, decay: 0.05, ..Adam::default() };
        let trajectory = descend(&adam, &[0.9, 0.1], &NO_LIMITS, &rules(5000), &mut Rng::new(1), bowl).unwrap();

        assert!(trajectory.iterations() < 5000);
        assert!(trajectory.final_loss <= 0.01);
        assert!(trajectory.losses[..trajectory.iterations() - 1].iter().all(|&loss| loss > 0.01));
        assert!((trajectory.final_params[0] - 0.3).abs() < 0.01 && (trajectory.final_params[1] - 0.8).abs() < 0.01);
    }

    #[test]
    fn stops_at_max_iterations() {
        let constant = |_: usize, _: &[f64], _: &mut Rng| Ok::<_, ()>((5.0, vec![1.0, 1.0]));
        let trajectory = descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &rules(12), &mut Rng::new(1), constant);
        assert_eq!(trajectory.unwrap().iterations(), 12);
    }

    #[test]
    fn never_runs_when_the_threshold_is_above_the_starting_loss() {
        let stop = StopRules { threshold: 100.0, ..rules(10) };
        let trajectory = descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &stop, &mut Rng::new(1), bowl).unwrap();

        assert_eq!(trajectory.iterations(), 0);
        assert_eq!(trajectory.final_loss, 100.0);
        assert_eq!(trajectory.final_params, [0.0, 0.0]);
    }

    #[test]
    fn nan_loss_stops_the_loop() {
        let objective = |iteration: usize, _: &[f64], _: &mut Rng| {
            Ok::<_, ()>((if iteration == 3 { f64::NAN } else { 5.0 }, vec![0.0, 0.0]))
        };
        let trajectory =
            descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &rules(10), &mut Rng::new(1), objective).unwrap();

        assert_eq!(trajectory.iterations(), 4);
        assert!(trajectory.final_loss.is_nan());
    }

    #[test]
    fn patience_stops_a_loss_that_is_not_improving() {
        let stop = StopRules { patience: Some(3), loss_window: 4, ..rules(100) };
        let constant = |_: usize, _: &[f64], _: &mut Rng| Ok::<_, ()>((5.0, vec![1.0, 1.0]));
        let trajectory = descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &stop, &mut Rng::new(1), constant);

        // The first full window sets the average to beat; the next three checks do not beat it
        assert_eq!(trajectory.unwrap().iterations(), 4 + 3);
    }

    #[test]
    fn patience_resets_while_the_average_keeps_dropping() {
        let stop = StopRules { patience: Some(3), loss_window: 4, min_improvement: 0.01, ..rules(40) };
        let halving = |iteration: usize, _: &[f64], _: &mut Rng| {
            Ok::<_, ()>((50.0 * 0.5f64.powi(iteration as i32), vec![1.0, 1.0]))
        };
        let trajectory = descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &stop, &mut Rng::new(1), halving).unwrap();

        // 50 * 0.5^k first drops to the threshold of 0.01 at k = 13
        assert_eq!(trajectory.iterations(), 14);
    }

    #[test]
    fn objective_errors_are_returned() {
        let failing = |_: usize, _: &[f64], _: &mut Rng| Err::<(f64, Vec<f64>), _>("no");
        let result = descend(&Adam::default(), &[0.5, 0.5], &NO_LIMITS, &rules(10), &mut Rng::new(1), failing);
        assert_eq!(result.unwrap_err(), "no");
    }

    #[test]
    fn nan_mean_skips_nan() {
        assert_eq!(nan_mean(&[1.0, f64::NAN, 3.0]), 2.0);
        assert!(nan_mean(&[f64::NAN]).is_nan());
        assert!(nan_mean(&[]).is_nan());
    }

    #[test]
    fn candidates_are_separated_and_sorted_by_loss() {
        let history = vec![
            vec![3.0, 0.50, 0.50],
            vec![1.0, 0.20, 0.20],
            vec![f64::NAN, 0.90, 0.90],
            vec![1.5, 0.205, 0.195],
            vec![2.0, 0.20, 0.40],
        ];

        let selected = select_candidates(&history, 10, 0.01);
        assert_eq!(selected, vec![&[0.20, 0.20][..], &[0.20, 0.40][..], &[0.50, 0.50][..]]);

        assert_eq!(select_candidates(&history, 2, 0.01).len(), 2);
        assert_eq!(select_candidates(&history, 10, 0.0).len(), 4);
        assert!(select_candidates(&history, 0, 0.01).is_empty());
    }

    fn arc_curve() -> Curve {
        // Three short arcs with cusps at their ends
        let count = 30usize;
        let rows = 0..count;
        Curve::new(
            rows.clone().map(|row| row as i64 + 1).collect(),
            rows.clone().map(|row| 200.0 + 0.4 * row as f64).collect(),
            rows.clone().map(|row| -60.0 + 0.8 * ((row % 10) as f64 - 4.5).abs()).collect(),
            rows.clone().map(|row| 180.0 + 9.0 * (row % 10) as f64).collect(),
            rows.clone().map(|row| (row / 10) as i64 + 1).collect(),
            rows.map(|row| row % 10 == 0 || row % 10 == 9).collect(),
        )
        .unwrap()
    }

    fn options(batch_size: usize, max_iterations: usize, rescore_count: Option<usize>) -> FitOptions {
        FitOptions { batch_size, gradient_step: 0.02, rescore_count, rules: rules(max_iterations) }
    }

    #[test]
    fn minimize_is_reproducible_for_a_seed() {
        let (interior, curve) = (interior1(), arc_curve());
        let adam = Adam { alpha: 0.05, decay: 0.05, ..Adam::default() };
        let run = |seed| minimize(&interior, &curve, &[0.4, 0.6], &NO_LIMITS, &adam, &options(8, 15, None), seed, None);

        let first = run(7).unwrap();
        assert_eq!(first.trajectory.iterations(), 15);
        assert_eq!(first, run(7).unwrap());
        assert_ne!(first.trajectory.losses, run(8).unwrap().trajectory.losses);
        assert!(first.best.batch_loss.is_none());
        assert!(first.trajectory.losses.iter().all(|&loss| loss >= first.best.loss));
    }

    #[test]
    fn minimize_rescores_the_best_case_on_the_whole_curve() {
        let (interior, curve) = (interior1(), arc_curve());
        let adam = Adam { alpha: 0.05, decay: 0.05, ..Adam::default() };
        let fit = minimize(&interior, &curve, &[0.4, 0.6], &NO_LIMITS, &adam, &options(8, 15, Some(3)), 7, None).unwrap();

        let evaluator = Evaluator::new(&interior);
        let full_loss = evaluator.loss(&curve, &curve.cusps(), &fit.best.parameters).unwrap();
        assert_eq!(fit.best.loss, full_loss);

        let iteration = (0..15).find(|&row| fit.trajectory.params_at(row) == fit.best.parameters).unwrap();
        assert_eq!(fit.best.batch_loss, Some(fit.trajectory.losses[iteration]));
    }

    #[test]
    fn minimize_uses_the_given_batches() {
        let (interior, curve) = (interior1(), arc_curve());
        let batches: Vec<Vec<usize>> = (0..5).map(|row| (row..row + 8).collect()).collect();
        let run = |seed| {
            minimize(&interior, &curve, &[0.4, 0.6], &NO_LIMITS, &Adam::default(), &options(8, 5, None), seed, Some(&batches))
        };

        assert_eq!(run(1).unwrap(), run(2).unwrap());

        let evaluator = Evaluator::new(&interior);
        let expected = evaluator.loss(&curve.select(&batches[0]), &curve.cusps(), &[0.4, 0.6]).unwrap();
        assert_eq!(run(1).unwrap().trajectory.losses[0], expected);
    }

    #[test]
    fn minimize_rejects_bad_batches_and_parameters() {
        let (interior, curve) = (interior1(), arc_curve());
        let run = |start: &[f64], batch_size, batches: Option<&[Vec<usize>]>| {
            minimize(&interior, &curve, start, &NO_LIMITS, &Adam::default(), &options(batch_size, 5, None), 1, batches)
        };

        assert_eq!(run(&[0.4, 0.6], 31, None).unwrap_err(), FitError::BatchSize { batch_size: 31, points: 30 });
        assert!(matches!(run(&[0.4, 0.6], 8, Some(&[vec![0, 30]])).unwrap_err(), FitError::BatchIndices(_)));
        assert!(matches!(run(&[0.4, 0.6], 8, Some(&[vec![0, 1, 2]])).unwrap_err(), FitError::BatchIndices(_)));
        assert_eq!(run(&[0.4], 8, None).unwrap_err(), FitError::ParameterCount(1));
    }

    #[test]
    fn rank_fits_scores_candidates_on_the_whole_curve() {
        let (interior, curve) = (interior1(), arc_curve());
        let history = vec![vec![1.0, 0.4, 0.6], vec![0.5, 0.7, 0.3], vec![f64::NAN, 0.1, 0.9], vec![0.7, 0.7, 0.3]];

        let ranked = rank_fits(&interior, &curve, &history, 10, 0.01).unwrap();

        assert_eq!(ranked.len(), 2);
        assert!(ranked[0][0] <= ranked[1][0]);
        let evaluator = Evaluator::new(&interior);
        for row in &ranked {
            assert_eq!(row[0], evaluator.loss(&curve, &curve.cusps(), &row[1..]).unwrap());
        }
    }
    #[test]
    fn minimize_stops_when_it_is_interrupted() {
        use std::cell::Cell;

        let interior = interior1();
        let curve = arc_curve();
        let asked = Cell::new(0);
        let interrupted = || {
            asked.set(asked.get() + 1);
            asked.get() > 4
        };

        let result = minimize_unless(
            &interior,
            &curve,
            &[0.4, 0.6],
            &NO_LIMITS,
            &Adam::default(),
            &options(8, 1000, None),
            1,
            None,
            &interrupted,
        );

        assert_eq!(result.unwrap_err(), FitError::Interrupted);
        // Asked once per iteration, and stopped at the first yes
        assert_eq!(asked.get(), 5);
    }
}
