//! Fatigue life: Basquin, Miner and rainflow counting.
//!
//! Original sources followed
//! -------------------------
//!
//! CalculiX implements cyclic crack propagation, not an S-N fatigue life
//! module.  The manual ("Crack propagation") defines the LCF/HCF terminology,
//! the Paris-law factor `(da/dN)_ref (dK/dK_ref)^m`, and `*HCF` for the
//! superposition of a scaled modal stress on a static mission step
//! (`src/hcfs.f`, `src/combilcfhcf.f`):
//!
//! ```text
//! stress_lcf+hcf = stress_mission + hcf_stress
//! stress_lcf-hcf = stress_mission - hcf_stress
//! ```
//!
//! The S-N, Basquin and Miner routines below are the standard constant
//! amplitude/spectrum utilities requested by the wave-4 contract.  They are
//! deliberately independent of the finite-element mesh: the integration layer
//! will feed them the stress history obtained from the `*HCF` superposition or
//! from a transient calculation.
//!
//! * **Basquin** — `sigma_a = sigma_f' (2N)^b`, fitted as a straight line in
//!   `(log10 N, log10 sigma_a)` by least squares.  With exactly two points the
//!   fit is exact and `N = 10^((log10 sigma_a - a)/b)`.
//! * **Miner** — Palmgren-Miner linear damage `D = sum n_i / N_i`; failure is
//!   `D = 1`.  [`fatigue_life`] with [`FatigueMethod::Miner`] uses the
//!   piecewise log-log interpolation of the S-N table (the usual "S-N curve"
//!   reading), while [`FatigueMethod::Basquin`] uses the global power-law fit.
//! * **Rainflow** — ASTM E1049-85 three-point algorithm on the extracted
//!   reversals, returning `(amplitude, mean)` pairs.

use crate::error::OptError;

/// Constant-amplitude fatigue method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FatigueMethod {
    /// Global log-log (Basquin) fit of the S-N table.
    Basquin,
    /// Piecewise log-log interpolation of the S-N table, suitable for Miner
    /// damage accumulation.
    Miner,
}

/// Number of cycles to failure for one constant stress amplitude.
///
/// `sn` is a table of `(stress_amplitude, cycles_to_failure)` pairs with
/// positive amplitudes and cycle counts.  At least two points are required.
///
/// * [`FatigueMethod::Basquin`] fits `log10(sigma) = a + b log10(N)` globally
///   and evaluates the inverse at `stress_amplitude`.
/// * [`FatigueMethod::Miner`] interpolates the table segment-wise in log-log
///   space; outside the table the nearest segment is extrapolated.
///
/// Returns `N` in cycles.
pub fn fatigue_life(
    stress_amplitude: f64,
    sn: &[(f64, f64)],
    method: FatigueMethod,
) -> Result<f64, OptError> {
    if !stress_amplitude.is_finite() || stress_amplitude <= 0.0 {
        return Err(OptError::InvalidStressAmplitude(stress_amplitude));
    }
    validate_sn(sn)?;

    let life = match method {
        FatigueMethod::Basquin => {
            let (intercept, slope) = basquin_fit(sn)?;
            let log_life = (stress_amplitude.log10() - intercept) / slope;
            10.0_f64.powf(log_life)
        }
        FatigueMethod::Miner => {
            let (lower_stress, lower_cycles, upper_stress, upper_cycles) =
                bracketing_segment(stress_amplitude, sn);
            // log N is linear in log S on each segment.
            let log_life = lower_cycles.log10()
                + (stress_amplitude.log10() - lower_stress.log10())
                    / (upper_stress.log10() - lower_stress.log10())
                    * (upper_cycles.log10() - lower_cycles.log10());
            10.0_f64.powf(log_life)
        }
    };

    if !life.is_finite() || life <= 0.0 {
        return Err(OptError::InvalidSnCurve(
            "the evaluated fatigue life is not finite and positive".into(),
        ));
    }
    Ok(life)
}

/// Basquin coefficients `(sigma_f', b)` of `sigma_a = sigma_f' (2N)^b`.
///
/// The fit is performed on `(log10 N, log10 sigma_a)`.  The returned
/// `sigma_f'` includes the `2^b` factor, so that the standard Basquin form is
/// reproduced exactly.  The slope `b` must be negative (fatigue life grows as
/// the amplitude decreases).
pub fn basquin_coefficients(sn: &[(f64, f64)]) -> Result<(f64, f64), OptError> {
    validate_sn(sn)?;
    let (intercept, slope) = basquin_fit(sn)?;
    // sigma = 10^intercept * N^slope = 10^intercept / 2^slope * (2N)^slope.
    let sigma_f_prime = 10.0_f64.powf(intercept) / 2.0_f64.powf(slope);
    Ok((sigma_f_prime, slope))
}

/// Palmgren-Miner accumulated damage of a stress spectrum.
///
/// `blocks` contains `(stress_amplitude, cycles)` pairs.  Each block damage is
/// `n_i / N_i` with `N_i` from [`fatigue_life`]; the returned damage is the sum
/// `D`.  Failure is predicted at `D = 1`.
pub fn miner_damage(
    blocks: &[(f64, f64)],
    sn: &[(f64, f64)],
    method: FatigueMethod,
) -> Result<f64, OptError> {
    validate_sn(sn)?;
    let mut damage = 0.0;
    for &(amplitude, cycles) in blocks {
        if !amplitude.is_finite() || amplitude <= 0.0 {
            return Err(OptError::InvalidStressAmplitude(amplitude));
        }
        if !cycles.is_finite() || cycles < 0.0 {
            return Err(OptError::InvalidFatigueBlock(format!(
                "block cycles must be finite and non-negative, got {cycles}"
            )));
        }
        let life = fatigue_life(amplitude, sn, method)?;
        damage += cycles / life;
    }
    if !damage.is_finite() {
        return Err(OptError::NonFinite("Miner damage"));
    }
    Ok(damage)
}

/// Number of repetitions of a stress spectrum until Miner failure (`D = 1`).
///
/// This differs from [`fatigue_life`]: `fatigue_life` is the life of a single
/// constant-amplitude block, whereas this routine returns `1 / D` for the
/// complete block spectrum.
pub fn miner_life(
    blocks: &[(f64, f64)],
    sn: &[(f64, f64)],
    method: FatigueMethod,
) -> Result<f64, OptError> {
    let damage = miner_damage(blocks, sn, method)?;
    if damage <= 0.0 {
        return Ok(f64::INFINITY);
    }
    let life = 1.0 / damage;
    if !life.is_finite() {
        return Err(OptError::NonFinite("Miner life"));
    }
    Ok(life)
}

/// Rainflow cycle counting (ASTM E1049-85 three-point algorithm).
///
/// The history is first reduced to its reversals (peaks and valleys; a
/// monotonic sample between two extrema is not a reversal).  Then the
/// three-point rule is applied to a stack of reversals:
///
/// * let `X` be the range between the first two of the last three points and
///   `Y` the range between the last two;
/// * if `X >= Y`, `X` is a closed cycle: record `(X/2, mean)` and remove the
///   two points that delimit it; otherwise continue.
///
/// Remaining ranges are emitted as half-cycles (the return type has no cycle
/// count, so they are returned as `(range/2, mean)` pairs).  The amplitude is
/// half the range and the mean is the average of the two delimiters, which is
/// the usual rainflow output.
///
/// For the sequence `[0, 1, -1, 2, 0]` the routine returns
/// `[(1.5, 0.5), (0.5, 0.5)]`: the reversal from -1 to 2 (range 3) and the
/// cycle from 0 to 1 (range 1).
pub fn rainflow(stress_history: &[f64]) -> Vec<(f64, f64)> {
    let reversals = extract_reversals(stress_history);
    if reversals.len() < 2 {
        return Vec::new();
    }

    let mut stack = Vec::with_capacity(reversals.len());
    let mut cycles = Vec::new();

    for &point in &reversals {
        stack.push(point);
        while stack.len() >= 3 {
            let n = stack.len();
            let range_first = (stack[n - 3] - stack[n - 2]).abs();
            let range_last = (stack[n - 2] - stack[n - 1]).abs();
            if range_first >= range_last {
                let mean = 0.5 * (stack[n - 3] + stack[n - 2]);
                if range_first > 0.0 {
                    cycles.push((0.5 * range_first, mean));
                }
                // Remove the two points delimiting the closed cycle, keeping
                // the most recent point.
                stack.drain(n - 3..n - 1);
            } else {
                break;
            }
        }
    }

    // Residual half-cycles.
    for pair in stack.windows(2) {
        let range = (pair[1] - pair[0]).abs();
        if range > 0.0 {
            cycles.push((0.5 * range, 0.5 * (pair[0] + pair[1])));
        }
    }

    cycles
}

/// Extracts the turning points (reversals) of a sampled stress history.
fn extract_reversals(history: &[f64]) -> Vec<f64> {
    // Remove consecutive duplicates first.
    let mut reduced = Vec::with_capacity(history.len());
    for &value in history {
        if reduced.last().is_none_or(|last: &f64| *last != value) {
            reduced.push(value);
        }
    }
    if reduced.len() <= 2 {
        return reduced;
    }

    let mut reversals = Vec::with_capacity(reduced.len());
    reversals.push(reduced[0]);
    for window in reduced.windows(3) {
        let (previous, current, next) = (window[0], window[1], window[2]);
        let is_peak = current > previous && current > next;
        let is_valley = current < previous && current < next;
        if is_peak || is_valley {
            reversals.push(current);
        }
    }
    reversals.push(reduced[reduced.len() - 1]);
    reversals
}

fn validate_sn(sn: &[(f64, f64)]) -> Result<(), OptError> {
    if sn.len() < 2 {
        return Err(OptError::InvalidSnCurve(
            "at least two (amplitude, cycles) points are required".into(),
        ));
    }
    for (index, &(amplitude, cycles)) in sn.iter().enumerate() {
        if !amplitude.is_finite() || amplitude <= 0.0 {
            return Err(OptError::InvalidSnCurve(format!(
                "point {index} has a non-positive or non-finite amplitude {amplitude}"
            )));
        }
        if !cycles.is_finite() || cycles <= 0.0 {
            return Err(OptError::InvalidSnCurve(format!(
                "point {index} has a non-positive or non-finite cycle count {cycles}"
            )));
        }
    }
    Ok(())
}

/// Least-squares fit of `log10(sigma) = a + b log10(N)`.
fn basquin_fit(sn: &[(f64, f64)]) -> Result<(f64, f64), OptError> {
    let count = sn.len() as f64;
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    for &(amplitude, cycles) in sn {
        sum_x += cycles.log10();
        sum_y += amplitude.log10();
    }
    let mean_x = sum_x / count;
    let mean_y = sum_y / count;

    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for &(amplitude, cycles) in sn {
        let dx = cycles.log10() - mean_x;
        let dy = amplitude.log10() - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
    }
    if sxx <= 0.0 {
        return Err(OptError::InvalidSnCurve(
            "the S-N points must have distinct cycle counts".into(),
        ));
    }
    let slope = sxy / sxx;
    if !slope.is_finite() || slope >= 0.0 {
        return Err(OptError::InvalidSnCurve(
            "the S-N slope must be negative (stress decreases with life)".into(),
        ));
    }
    let intercept = mean_y - slope * mean_x;
    Ok((intercept, slope))
}

/// Returns the two S-N points bracketing `amplitude` in log-log space.
///
/// The table is sorted by amplitude.  Below/above the table the first/last
/// segment is extrapolated, as is customary for an S-N curve without an
/// endurance limit.
fn bracketing_segment(amplitude: f64, sn: &[(f64, f64)]) -> (f64, f64, f64, f64) {
    let mut sorted: Vec<(f64, f64)> = sn.to_vec();
    sorted.sort_by(|left, right| left.0.total_cmp(&right.0));

    let index = sorted
        .windows(2)
        .position(|pair| amplitude <= pair[1].0)
        .unwrap_or(sorted.len() - 2);
    let (lower_stress, lower_cycles) = sorted[index];
    let (upper_stress, upper_cycles) = sorted[index + 1];
    (lower_stress, lower_cycles, upper_stress, upper_cycles)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SN: [(f64, f64); 2] = [(200.0, 1.0e4), (100.0, 1.0e6)];

    #[test]
    fn basquin_reproduces_a_two_point_curve() {
        let life = fatigue_life(200.0, &SN, FatigueMethod::Basquin).unwrap();
        assert!((life / 1.0e4 - 1.0).abs() < 1e-10);
        let life = fatigue_life(100.0, &SN, FatigueMethod::Basquin).unwrap();
        assert!((life / 1.0e6 - 1.0).abs() < 1e-10);
    }

    #[test]
    fn basquin_coefficients_follow_the_standard_form() {
        let (sigma_f_prime, slope) = basquin_coefficients(&SN).unwrap();
        // sigma = sigma_f' (2N)^b; check both tabulated points.
        for &(amplitude, cycles) in &SN {
            let predicted = sigma_f_prime * (2.0 * cycles).powf(slope);
            assert!((predicted / amplitude - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn miner_damage_and_life() {
        let blocks = [(200.0, 1000.0), (100.0, 5000.0)];
        let damage = miner_damage(&blocks, &SN, FatigueMethod::Miner).unwrap();
        // 1000/1e4 + 5000/1e6 = 0.1 + 0.005
        assert!((damage - 0.105).abs() < 1e-14);
        let life = miner_life(&blocks, &SN, FatigueMethod::Miner).unwrap();
        assert!((life - 1.0 / 0.105).abs() < 1e-10);
    }

    #[test]
    fn piecewise_miner_interpolation_between_points() {
        let sn = [(100.0, 1.0e6), (150.0, 5.0e4), (200.0, 1.0e4)];
        let life = fatigue_life(125.0, &sn, FatigueMethod::Miner).unwrap();
        let expected = 10.0_f64.powf(
            6.0 + (125.0_f64.log10() - 2.0) / (150.0_f64.log10() - 2.0) * (5.0e4_f64.log10() - 6.0),
        );
        assert!((life / expected - 1.0).abs() < 1e-12);
    }

    #[test]
    fn rainflow_known_sequence() {
        let cycles = rainflow(&[0.0, 1.0, -1.0, 2.0, 0.0]);
        assert_eq!(cycles.len(), 2);
        assert!((cycles[0].0 - 1.5).abs() < 1e-14);
        assert!((cycles[0].1 - 0.5).abs() < 1e-14);
        assert!((cycles[1].0 - 0.5).abs() < 1e-14);
        assert!((cycles[1].1 - 0.5).abs() < 1e-14);
    }

    #[test]
    fn rainflow_full_sine_cycle() {
        // The zero crossing between +1 and -1 is not a reversal.
        let cycles = rainflow(&[0.0, 1.0, 0.0, -1.0, 0.0]);
        assert_eq!(cycles.len(), 1);
        assert!((cycles[0].0 - 1.0).abs() < 1e-14);
        assert!(cycles[0].1.abs() < 1e-14);
    }

    #[test]
    fn rainflow_degenerate_histories() {
        assert!(rainflow(&[]).is_empty());
        assert!(rainflow(&[2.0]).is_empty());
        assert!(rainflow(&[1.0, 1.0, 1.0]).is_empty());
    }

    #[test]
    fn invalid_sn_data_is_reported() {
        assert!(matches!(
            fatigue_life(100.0, &[(100.0, 1.0e5)], FatigueMethod::Basquin),
            Err(OptError::InvalidSnCurve(_))
        ));
        assert!(matches!(
            fatigue_life(0.0, &SN, FatigueMethod::Basquin),
            Err(OptError::InvalidStressAmplitude(_))
        ));
        // Increasing stress with life -> positive slope -> invalid.
        assert!(matches!(
            fatigue_life(
                100.0,
                &[(100.0, 1.0e4), (200.0, 1.0e6)],
                FatigueMethod::Basquin
            ),
            Err(OptError::InvalidSnCurve(_))
        ));
    }
}
