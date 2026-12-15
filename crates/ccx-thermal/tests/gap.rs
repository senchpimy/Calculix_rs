//! `*GAP CONDUCTANCE` thermal contact tests
//! (`../src/gapconductances.f`, `../src/materialdata_sp.f`,
//! `../src/springstiff_f2f_th.f`, `../src/springforc_n2f_th.f`).

use ccx_fem::shape;
use ccx_model::GapConductance;
use ccx_thermal::{
    GapConductanceTable, GapPoint, ThermalError, gap_conductance_interface, gap_conductance_point,
};

fn assert_close(got: f64, want: f64, tol: f64, what: &str) {
    let scale = got.abs().max(want.abs()).max(1.0);
    assert!(
        (got - want).abs() <= tol * scale,
        "{what}: got {got:.15e}, want {want:.15e} (|diff| = {:.3e} > {:.3e})",
        (got - want).abs(),
        tol * scale
    );
}

#[test]
fn reference_decks_constant_table() {
    // `../test/contact7.inp`, `contact8.inp` and `contact9.inp`:
    //   *GAP CONDUCTANCE
    //   1.
    // (conductance = 1, blank pressure and temperature read as 0).
    let table = GapConductanceTable::new(vec![(1.0, 0.0, 0.0)]);
    for p in [0.0, 1.0, 1.0e8] {
        for t in [-273.15, 0.0, 2000.0] {
            assert_close(table.evaluate(p, t).unwrap(), 1.0, 1e-14, "constant 1");
        }
    }
    let from_model = GapConductanceTable::from_model(&GapConductance {
        table: vec![(1.0, 0.0, 0.0)],
        user: false,
    });
    assert_eq!(from_model, table);
    assert_eq!(
        GapConductanceTable::constant(2.5)
            .evaluate(3.0, 4.0)
            .unwrap(),
        2.5
    );
}

#[test]
fn pressure_interpolation_and_clamping() {
    // One temperature: conductance 10 at p = 0, 30 at p = 100.
    let table = GapConductanceTable::new(vec![(10.0, 0.0, 50.0), (30.0, 100.0, 50.0)]);
    assert_close(table.evaluate(0.0, 20.0).unwrap(), 10.0, 1e-14, "p = 0");
    assert_close(table.evaluate(50.0, 20.0).unwrap(), 20.0, 1e-14, "p = 50");
    assert_close(table.evaluate(100.0, 20.0).unwrap(), 30.0, 1e-14, "p = 100");
    assert_close(
        table.evaluate(-10.0, 20.0).unwrap(),
        10.0,
        1e-14,
        "clamp low",
    );
    assert_close(
        table.evaluate(200.0, 20.0).unwrap(),
        30.0,
        1e-14,
        "clamp high",
    );
}

#[test]
fn temperature_interpolation_ident2_semantics() {
    // T = 0: 10 at p = 0, 20 at p = 100.
    // T = 100: 30 at p = 0, 40 at p = 100.
    let table = GapConductanceTable::new(vec![
        (10.0, 0.0, 0.0),
        (20.0, 100.0, 0.0),
        (30.0, 0.0, 100.0),
        (40.0, 100.0, 100.0),
    ]);
    // Below / at the first temperature: first curve.
    assert_close(table.evaluate(0.0, -50.0).unwrap(), 10.0, 1e-14, "below T");
    assert_close(table.evaluate(0.0, 0.0).unwrap(), 10.0, 1e-14, "T = 0");
    // Above the last temperature: last curve.
    assert_close(table.evaluate(0.0, 150.0).unwrap(), 30.0, 1e-14, "above T");
    assert_close(
        table.evaluate(100.0, 100.0).unwrap(),
        40.0,
        1e-14,
        "T = 100",
    );
    // In between: linear blend at the same pressure.
    assert_close(table.evaluate(0.0, 50.0).unwrap(), 20.0, 1e-14, "p0 blend");
    assert_close(
        table.evaluate(100.0, 50.0).unwrap(),
        30.0,
        1e-14,
        "p100 blend",
    );
    assert_close(
        table.evaluate(50.0, 50.0).unwrap(),
        25.0,
        1e-14,
        "p50 blend",
    );
    assert_close(table.evaluate(25.0, 25.0).unwrap(), 17.5, 1e-14, "quarter");
}

#[test]
fn temperature_interpolation_merges_different_pressure_grids() {
    // T = 0:   p = [0, 100]   -> h = [10, 20]
    // T = 100: p = [50, 150]  -> h = [100, 200]
    // The intersection of the pressure domains is [50, 100]; `plmix`
    // builds the merged curve on it and `ident` clamps outside.
    let table = GapConductanceTable::new(vec![
        (10.0, 0.0, 0.0),
        (20.0, 100.0, 0.0),
        (100.0, 50.0, 100.0),
        (200.0, 150.0, 100.0),
    ]);
    // At T = 50 (ratio 0.5):
    //   p = 50 : curve0(50) = 15, curve1(50) = 100 -> 57.5
    //   p = 100: curve0(100) = 20, curve1(100) = 150 -> 85
    assert_close(table.evaluate(50.0, 50.0).unwrap(), 57.5, 1e-12, "node 50");
    assert_close(
        table.evaluate(100.0, 50.0).unwrap(),
        85.0,
        1e-12,
        "node 100",
    );
    assert_close(table.evaluate(75.0, 50.0).unwrap(), 71.25, 1e-12, "mid");
    assert_close(table.evaluate(0.0, 50.0).unwrap(), 57.5, 1e-12, "clamp low");
    assert_close(
        table.evaluate(500.0, 50.0).unwrap(),
        85.0,
        1e-12,
        "clamp high",
    );
}

#[test]
fn disjoint_curves_are_reported() {
    let table = GapConductanceTable::new(vec![
        (10.0, 0.0, 0.0),
        (20.0, 10.0, 0.0),
        (30.0, 20.0, 100.0),
        (40.0, 30.0, 100.0),
    ]);
    // Same temperature: fine.
    assert_close(table.evaluate(5.0, 0.0).unwrap(), 15.0, 1e-14, "low T");
    // Blending requires overlapping pressure ranges.
    assert!(matches!(
        table.evaluate(5.0, 50.0),
        Err(ThermalError::GapConductanceDisjoint)
    ));
}

#[test]
fn table_errors() {
    let user = GapConductanceTable {
        rows: vec![(1.0, 0.0, 0.0)],
        user: true,
    };
    assert!(matches!(
        user.evaluate(0.0, 0.0),
        Err(ThermalError::GapConductanceUser)
    ));
    let empty = GapConductanceTable::default();
    assert!(matches!(
        empty.evaluate(0.0, 0.0),
        Err(ThermalError::EmptyGapConductance)
    ));
    let negative = GapConductanceTable::new(vec![(-1.0, 0.0, 0.0)]);
    assert!(matches!(
        negative.evaluate(0.0, 0.0),
        Err(ThermalError::InvalidParameter { .. })
    ));
    let ok = GapConductanceTable::constant(1.0);
    assert!(matches!(
        ok.evaluate(f64::NAN, 0.0),
        Err(ThermalError::InvalidParameter { .. })
    ));
    assert!(matches!(
        ok.evaluate(0.0, f64::INFINITY),
        Err(ThermalError::InvalidParameter { .. })
    ));
}

#[test]
fn node_to_face_point() {
    // `springstiff_n2f_th.f` / `springforc_n2f_th.f`:
    // 4 master nodes (psi = 0.25 each), one slave node (phi = 1).
    let table = GapConductanceTable::constant(2.0);
    let psi = [0.25, 0.25, 0.25, 0.25];
    let phi = [1.0];
    let point = GapPoint {
        master_shape: &psi,
        slave_shape: &phi,
        area: 0.5,
        pressure: 10.0,
        slave_temperature: 0.0,
        master_temperature: 100.0,
    };
    let result = gap_conductance_point(&table, &point).unwrap();
    // constant = h A = 1, dtemp = 100.
    assert_eq!(result.matrix.len(), 25);
    assert_eq!(result.internal_flux.len(), 5);
    for i in 0..5 {
        for j in 0..5 {
            assert_close(
                result.matrix[i * 5 + j],
                result.matrix[j * 5 + i],
                1e-14,
                "symmetry",
            );
        }
        let row_sum: f64 = (0..5).map(|j| result.matrix[i * 5 + j]).sum();
        assert_close(row_sum, 0.0, 1e-13, "row sum");
    }
    // Matrix entries: h A [psi psi^T, -psi; -psi^T, 1].
    for i in 0..4 {
        for j in 0..4 {
            assert_close(result.matrix[i * 5 + j], 0.0625, 1e-14, "master block");
        }
        assert_close(result.matrix[i * 5 + 4], -0.25, 1e-14, "coupling");
        assert_close(result.matrix[4 * 5 + i], -0.25, 1e-14, "coupling");
    }
    assert_close(result.matrix[24], 1.0, 1e-14, "slave diag");
    // K T = internal flux: master nodes +25 each, slave -100.
    let temperatures = [100.0, 100.0, 100.0, 100.0, 0.0];
    let mut kt = [0.0; 5];
    for i in 0..5 {
        for j in 0..5 {
            kt[i] += result.matrix[i * 5 + j] * temperatures[j];
        }
    }
    for (i, &value) in result.internal_flux.iter().enumerate() {
        assert_close(value, kt[i], 1e-12, "K T = tnl");
    }
    for value in &result.internal_flux[..4] {
        assert_close(*value, 25.0, 1e-12, "master flux");
    }
    assert_close(result.internal_flux[4], -100.0, 1e-12, "slave flux");
    assert_close(
        result.internal_flux.iter().sum::<f64>(),
        0.0,
        1e-12,
        "total",
    );
    // External heat flow into the nodes is -tnl: the hot master loses heat
    // and the cold slave gains it.
    let external: Vec<f64> = result.internal_flux.iter().map(|v| -v).collect();
    assert!(external[0] < 0.0 && external[4] > 0.0);
    // Equal temperatures: no flow.
    let isothermal = GapPoint {
        master_temperature: 50.0,
        slave_temperature: 50.0,
        ..point
    };
    let zero = gap_conductance_point(&table, &isothermal).unwrap();
    assert!(zero.internal_flux.iter().all(|v| v.abs() < 1e-13));
}

#[test]
fn face_to_face_integral_over_a_unit_square() {
    // Bilinear master and slave faces on the same unit square; 2x2 Gauss
    // rule with area weights (1/4 each) as in `springstiff_f2f_th.f`.
    let table = GapConductanceTable::constant(3.0);
    let rule = ccx_fem::quadrature::quad(2);
    let shapes: Vec<Vec<f64>> = rule
        .iter()
        .map(|q| shape::quad4(q.point[0], q.point[1]).n)
        .collect();
    let points: Vec<GapPoint<'_>> = rule
        .iter()
        .zip(&shapes)
        .map(|(q, n)| GapPoint {
            master_shape: n,
            slave_shape: n,
            area: 0.25 * q.weight,
            pressure: 0.0,
            slave_temperature: 0.0,
            master_temperature: 10.0,
        })
        .collect();
    let result = gap_conductance_interface(4, 4, &table, &points).unwrap();
    assert_eq!(result.matrix.len(), 64);
    for i in 0..8 {
        let row: f64 = (0..8).map(|j| result.matrix[i * 8 + j]).sum();
        assert_close(row, 0.0, 1e-12, "row sum");
        for j in 0..8 {
            assert_close(
                result.matrix[i * 8 + j],
                result.matrix[j * 8 + i],
                1e-12,
                "symmetry",
            );
        }
    }
    // Constant temperature difference dT = 10 over the whole face: the total
    // internal master flow is h A dT = 3 * 1 * 10 = 30.
    let master_sum: f64 = (0..4).map(|i| result.internal_flux[i]).sum();
    let slave_sum: f64 = (4..8).map(|i| result.internal_flux[i]).sum();
    assert_close(master_sum, 30.0, 1e-12, "h A dT");
    assert_close(slave_sum, -30.0, 1e-12, "conservation");
}

#[test]
fn face_to_face_matches_master_slave_temperature_fields() {
    // Matching linear temperature fields on both surfaces: the interpolated
    // master and slave temperatures at coincident points are equal, so the
    // internal flux of the nodal temperatures vanishes.
    let table = GapConductanceTable::constant(5.0);
    let rule = ccx_fem::quadrature::quad(2);
    let shapes: Vec<Vec<f64>> = rule
        .iter()
        .map(|q| shape::quad4(q.point[0], q.point[1]).n)
        .collect();
    let points: Vec<GapPoint<'_>> = rule
        .iter()
        .zip(&shapes)
        .map(|(q, n)| {
            let t = 20.0 + 3.0 * q.point[0] - 2.0 * q.point[1];
            GapPoint {
                master_shape: n,
                slave_shape: n,
                area: 0.25 * q.weight,
                pressure: 0.0,
                slave_temperature: t,
                master_temperature: t,
            }
        })
        .collect();
    let result = gap_conductance_interface(4, 4, &table, &points).unwrap();
    assert!(
        result.internal_flux.iter().all(|v| v.abs() < 1e-11),
        "zero net flow: {:?}",
        result.internal_flux
    );
    // Nodal temperatures of T = 20 + 3 xi - 2 eta: 19, 25, 21, 15.
    let nodal = [19.0, 25.0, 21.0, 15.0, 19.0, 25.0, 21.0, 15.0];
    for i in 0..8 {
        let kt: f64 = (0..8).map(|j| result.matrix[i * 8 + j] * nodal[j]).sum();
        assert_close(kt, 0.0, 1e-10, "K T of a matching linear field");
    }
}

#[test]
fn interface_accumulates_multiple_points_and_errors() {
    let table = GapConductanceTable::constant(1.0);
    let psi = [0.5, 0.5];
    let phi = [1.0];
    let points = [
        GapPoint {
            master_shape: &psi,
            slave_shape: &phi,
            area: 0.5,
            pressure: 1.0,
            slave_temperature: 0.0,
            master_temperature: 10.0,
        },
        GapPoint {
            master_shape: &psi,
            slave_shape: &phi,
            area: 0.5,
            pressure: 1.0,
            slave_temperature: 0.0,
            master_temperature: 10.0,
        },
    ];
    let r = gap_conductance_interface(2, 1, &table, &points).unwrap();
    // Two points of h A = 0.5 each -> total 1.0 * dT = 10 on the master.
    assert_close(r.internal_flux[0], 5.0, 1e-12, "point sum master");
    assert_close(r.internal_flux[2], -10.0, 1e-12, "point sum slave");
    for i in 0..3 {
        let row: f64 = (0..3).map(|j| r.matrix[i * 3 + j]).sum();
        assert_close(row, 0.0, 1e-12, "row sum");
    }

    // Shape length mismatch.
    let bad = GapPoint {
        master_shape: &[1.0],
        slave_shape: &phi,
        area: 1.0,
        pressure: 0.0,
        slave_temperature: 0.0,
        master_temperature: 0.0,
    };
    assert!(matches!(
        gap_conductance_interface(2, 1, &table, &[bad]),
        Err(ThermalError::GapShapeLength { .. })
    ));
    // Negative area.
    let bad_area = GapPoint {
        master_shape: &psi,
        slave_shape: &phi,
        area: -1.0,
        pressure: 0.0,
        slave_temperature: 0.0,
        master_temperature: 0.0,
    };
    assert!(matches!(
        gap_conductance_point(&table, &bad_area),
        Err(ThermalError::InvalidParameter { .. })
    ));
    // Non-finite temperature.
    let bad_t = GapPoint {
        master_shape: &psi,
        slave_shape: &phi,
        area: 1.0,
        pressure: 0.0,
        slave_temperature: f64::NAN,
        master_temperature: 0.0,
    };
    assert!(matches!(
        gap_conductance_point(&table, &bad_t),
        Err(ThermalError::InvalidParameter { .. })
    ));
    // Empty interface.
    assert!(matches!(
        gap_conductance_interface(0, 0, &table, &[]),
        Err(ThermalError::Degenerate(_))
    ));
}
