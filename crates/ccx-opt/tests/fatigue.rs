//! Integration tests for fatigue life, Miner damage and rainflow counting.

use ccx_opt::{
    FatigueMethod, OptError, basquin_coefficients, fatigue_life, miner_damage, miner_life, rainflow,
};

const SN: [(f64, f64); 2] = [(200.0, 1.0e4), (100.0, 1.0e6)];

#[test]
fn basquin_life_for_a_known_sn_pair() {
    // Two-point log-log curve: sigma = 800 N^-0.150515...
    assert!(
        (fatigue_life(200.0, &SN, FatigueMethod::Basquin).unwrap() / 1.0e4 - 1.0).abs() < 1e-10
    );
    assert!(
        (fatigue_life(100.0, &SN, FatigueMethod::Basquin).unwrap() / 1.0e6 - 1.0).abs() < 1e-10
    );

    // Analytic interpolation at 150 MPa:
    // log N = (log10(150) - a) / b, with a = log10(800),
    // b = (log10(100) - log10(200)) / (6 - 4) = -log10(2)/2.
    let slope = -2.0_f64.log10() / 2.0;
    let intercept = 200.0_f64.log10() - slope * 4.0;
    let expected = 10.0_f64.powf((150.0_f64.log10() - intercept) / slope);
    let life = fatigue_life(150.0, &SN, FatigueMethod::Basquin).unwrap();
    assert!((life / expected - 1.0).abs() < 1e-12);

    let (sigma_f_prime, b) = basquin_coefficients(&SN).unwrap();
    assert!((b - slope).abs() < 1e-12);
    // sigma_f' refers to the (2N)^b form; sigma_f' * 2^b is the coefficient
    // of the N^b form (800 for this curve).
    assert!((sigma_f_prime * 2.0_f64.powf(b) - 800.0).abs() < 1e-10);
}

#[test]
fn miner_damage_accumulates_linearly() {
    let blocks = [(200.0, 1000.0), (150.0, 2000.0), (100.0, 5000.0)];
    let damage = miner_damage(&blocks, &SN, FatigueMethod::Miner).unwrap();
    let n150 = fatigue_life(150.0, &SN, FatigueMethod::Miner).unwrap();
    let expected = 1000.0 / 1.0e4 + 2000.0 / n150 + 5000.0 / 1.0e6;
    assert!((damage - expected).abs() < 1e-12);

    let repetitions = miner_life(&blocks, &SN, FatigueMethod::Miner).unwrap();
    assert!((repetitions * damage - 1.0).abs() < 1e-12);
}

#[test]
fn miner_life_is_infinite_without_damage() {
    let life = miner_life(&[(100.0, 0.0)], &SN, FatigueMethod::Miner).unwrap();
    assert!(life.is_infinite());
}

#[test]
fn rainflow_known_sequence_gives_expected_cycles() {
    let cycles = rainflow(&[0.0, 1.0, -1.0, 2.0, 0.0]);
    assert_eq!(cycles.len(), 2);
    assert!((cycles[0].0 - 1.5).abs() < 1e-14);
    assert!((cycles[0].1 - 0.5).abs() < 1e-14);
    assert!((cycles[1].0 - 0.5).abs() < 1e-14);
    assert!((cycles[1].1 - 0.5).abs() < 1e-14);
}

#[test]
fn rainflow_repeated_sine_cycles() {
    // Two full periods of a unit sine: repeated reversal pattern 0,+1,-1,0.
    let history = [0.0, 1.0, -1.0, 0.0, 1.0, -1.0, 0.0];
    let cycles = rainflow(&history);
    assert!(!cycles.is_empty());
    assert!(
        cycles
            .iter()
            .any(|(amplitude, _)| (*amplitude - 1.0).abs() < 1e-14)
    );
    assert!(cycles.iter().all(|(amplitude, _)| *amplitude > 0.0));
}

#[test]
fn fatigue_errors_are_reported() {
    assert!(matches!(
        fatigue_life(0.0, &SN, FatigueMethod::Basquin),
        Err(OptError::InvalidStressAmplitude(_))
    ));
    assert!(fatigue_life(100.0, &SN, FatigueMethod::Miner).is_ok());
    assert!(matches!(
        fatigue_life(100.0, &[(100.0, 1.0e5)], FatigueMethod::Basquin),
        Err(OptError::InvalidSnCurve(_))
    ));
    assert!(matches!(
        miner_damage(&[(100.0, -1.0)], &SN, FatigueMethod::Miner),
        Err(OptError::InvalidFatigueBlock(_))
    ));
    assert!(matches!(
        fatigue_life(
            100.0,
            &[(100.0, 1.0e4), (200.0, 1.0e6)],
            FatigueMethod::Basquin
        ),
        Err(OptError::InvalidSnCurve(_))
    ));
}
