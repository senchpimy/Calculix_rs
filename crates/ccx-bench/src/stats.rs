//! Timing and statistics helpers.
//!
//! Every measurement is a *batch* of operations: one sample is the wall time
//! of `iterations` calls divided by `iterations`.  The batch size is calibrated
//! once per measurement so that a sample lasts at least
//! [`BenchConfig::min_sample_ns`] (by default 15 ms), which keeps timer
//! overhead and scheduling noise below the reported resolution.
//!
//! A measurement consists of one warm-up batch followed by `runs` timed
//! batches.  The report uses the **median** (robust against a single scheduler
//! hiccup) and the population standard deviation of the per-operation times.
//!
//! All timing uses [`std::time::Instant`], and every result is passed through
//! [`std::hint::black_box`] so the optimiser cannot remove the measured work.

use std::hint::black_box;
use std::time::Instant;

/// Summary of one measurement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stats {
    /// Median of the per-operation samples.
    pub median: f64,
    /// Arithmetic mean of the per-operation samples.
    pub mean: f64,
    /// Population standard deviation of the per-operation samples.
    pub stddev: f64,
    /// Minimum per-operation sample.
    pub min: f64,
    /// Maximum per-operation sample.
    pub max: f64,
    /// Number of timed samples (`runs` in [`BenchConfig`]).
    pub samples: usize,
}

impl Stats {
    /// Relative standard deviation (`stddev / mean`), or zero for a zero mean.
    pub fn relative_stddev(&self) -> f64 {
        if self.mean == 0.0 {
            0.0
        } else {
            self.stddev / self.mean
        }
    }
}

/// Median of a slice.  The slice is sorted in place.
///
/// Returns `0.0` for an empty slice.  For an even number of samples the mean
/// of the two middle values is used.
pub fn median(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    values.sort_by(|a, b| a.total_cmp(b));
    let mid = values.len() / 2;
    if values.len() % 2 == 1 {
        values[mid]
    } else {
        0.5 * (values[mid - 1] + values[mid])
    }
}

/// Arithmetic mean of a slice (`0.0` when empty).
pub fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    values.iter().sum::<f64>() / values.len() as f64
}

/// Population standard deviation of a slice (`0.0` when empty).
pub fn stddev(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mu = mean(values);
    let variance = values
        .iter()
        .map(|v| {
            let d = v - mu;
            d * d
        })
        .sum::<f64>()
        / values.len() as f64;
    variance.sqrt()
}

/// Summarise a set of samples.  Does not modify the input.
pub fn summarize(values: &[f64]) -> Stats {
    let mut sorted = values.to_vec();
    Stats {
        median: median(&mut sorted),
        mean: mean(values),
        stddev: stddev(values),
        min: values.iter().copied().fold(f64::INFINITY, f64::min),
        max: values.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        samples: values.len(),
    }
}

/// Shape of a benchmark: warm-ups, timed runs and the minimum sample length.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BenchConfig {
    /// Timed batches per measurement (must be at least one).
    pub runs: usize,
    /// Untimed batches before the timed ones.
    pub warmup: usize,
    /// Minimum duration of one calibrated batch, in nanoseconds.
    pub min_sample_ns: u128,
}

impl Default for BenchConfig {
    fn default() -> Self {
        Self {
            runs: 7,
            warmup: 2,
            min_sample_ns: 15_000_000,
        }
    }
}

impl BenchConfig {
    /// Configuration used by `--quick`: five runs, smaller batches.
    pub fn quick() -> Self {
        Self {
            runs: 5,
            warmup: 1,
            min_sample_ns: 5_000_000,
        }
    }

    /// Clamp the run count to the documented minimum of five.
    pub fn with_runs(mut self, runs: usize) -> Self {
        self.runs = runs.max(5);
        self
    }
}

/// Result of [`bench`]: statistics plus the calibrated batch size.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BenchResult {
    /// Per-operation timing statistics (same unit as the closure output:
    /// nanoseconds per operation).
    pub stats: Stats,
    /// Operations per timed batch.
    pub iterations: usize,
    /// Total operations timed across every batch and warm-up.
    pub total_operations: usize,
}

impl BenchResult {
    /// Operations per second implied by the median time.
    pub fn per_second(&self) -> f64 {
        if self.stats.median > 0.0 {
            1.0e9 / self.stats.median
        } else {
            f64::INFINITY
        }
    }
}

/// Time `iterations` calls and return the total duration in nanoseconds.
fn time_batch<T, F: FnMut() -> T>(iterations: usize, mut f: F) -> u128 {
    let start = Instant::now();
    for _ in 0..iterations {
        black_box(f());
    }
    start.elapsed().as_nanos()
}

/// Calibrate the batch size from one single call.
fn calibrate<T, F: FnMut() -> T>(cfg: &BenchConfig, f: &mut F) -> usize {
    let start = Instant::now();
    black_box(f());
    let single = start.elapsed().as_nanos().max(1);
    let target = cfg.min_sample_ns.max(1);
    let iterations = (target / single).max(1);
    iterations.min(10_000_000) as usize
}

/// Measure a closure: calibrate, warm up, then time `cfg.runs` batches.
///
/// The returned median/stddev are **nanoseconds per operation**.
pub fn bench<T, F: FnMut() -> T>(cfg: &BenchConfig, mut f: F) -> BenchResult {
    let runs = cfg.runs.max(1);
    let iterations = calibrate(cfg, &mut f);
    for _ in 0..cfg.warmup {
        black_box(time_batch(iterations, &mut f));
    }
    let mut per_op = Vec::with_capacity(runs);
    for _ in 0..runs {
        let total = time_batch(iterations, &mut f);
        per_op.push(total as f64 / iterations as f64);
    }
    BenchResult {
        stats: summarize(&per_op),
        iterations,
        total_operations: iterations * (runs + cfg.warmup + 1),
    }
}

/// Least-squares slope of `ln(y)` against `ln(x)`.
///
/// Used for the complexity tables: a slope of 1 means linear scaling, 1.5-2 is
/// the range expected for sparse direct factorisation.  Returns `None` when
/// fewer than two strictly positive points are available or all `x` coincide.
pub fn loglog_slope(points: &[(f64, f64)]) -> Option<f64> {
    let usable: Vec<(f64, f64)> = points
        .iter()
        .copied()
        .filter(|&(x, y)| x > 0.0 && y > 0.0 && x.is_finite() && y.is_finite())
        .collect();
    if usable.len() < 2 {
        return None;
    }
    let xs: Vec<f64> = usable.iter().map(|(x, _)| x.ln()).collect();
    let ys: Vec<f64> = usable.iter().map(|(_, y)| y.ln()).collect();
    let mx = mean(&xs);
    let my = mean(&ys);
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(&ys) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    (den > 0.0).then_some(num / den)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_odd_and_even() {
        assert_eq!(median(&mut [3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&mut [4.0, 1.0, 3.0, 2.0]), 2.5);
        assert_eq!(median(&mut []), 0.0);
    }

    #[test]
    fn mean_and_stddev_match_population_formula() {
        let values = [1.0, 2.0, 3.0, 4.0];
        assert_eq!(mean(&values), 2.5);
        // population variance = 1.25
        assert!((stddev(&values) - 1.25_f64.sqrt()).abs() < 1e-15);
        assert_eq!(stddev(&[]), 0.0);
    }

    #[test]
    fn summarize_reports_order_statistics() {
        let stats = summarize(&[5.0, 1.0, 3.0]);
        assert_eq!(stats.median, 3.0);
        assert_eq!(stats.min, 1.0);
        assert_eq!(stats.max, 5.0);
        assert_eq!(stats.samples, 3);
        assert!((stats.relative_stddev() - stats.stddev / stats.mean).abs() < 1e-15);
    }

    #[test]
    fn bench_is_deterministic_in_shape() {
        let cfg = BenchConfig {
            runs: 5,
            warmup: 1,
            min_sample_ns: 50_000,
        };
        let mut counter = 0u64;
        let result = bench(&cfg, || {
            counter = counter.wrapping_add(1);
            counter
        });
        assert_eq!(result.stats.samples, 5);
        assert!(result.iterations >= 1);
        assert!(result.stats.median >= 0.0);
        assert!(result.stats.stddev >= 0.0);
        assert_eq!(result.total_operations, result.iterations * (5 + 1 + 1));
        assert!(result.per_second() > 0.0);
    }

    #[test]
    fn loglog_slope_recovers_power_law() {
        let points: Vec<(f64, f64)> = (1..=6)
            .map(|i| {
                let x = i as f64;
                (x, 3.0 * x.powf(1.5))
            })
            .collect();
        let slope = loglog_slope(&points).unwrap();
        assert!((slope - 1.5).abs() < 1e-12);
        assert!(loglog_slope(&[(1.0, 1.0)]).is_none());
        assert!(loglog_slope(&[(1.0, 1.0), (1.0, 2.0)]).is_none());
    }

    #[test]
    fn with_runs_clamps_to_five() {
        assert_eq!(BenchConfig::default().with_runs(2).runs, 5);
        assert_eq!(BenchConfig::default().with_runs(9).runs, 9);
    }
}
