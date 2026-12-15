//! Shared helpers for the integration tests.
#![allow(dead_code)]

use ccx_radiation::SurfacePatch;

/// Stefan-Boltzmann constant used by the reference decks
/// (`*PHYSICAL CONSTANTS, STEFAN BOLTZMANN=5.669E-8`).
pub const SIGMA_DECK: f64 = 5.669e-8;

/// Builds a rectangular patch from the corner `origin` and the two edge
/// vectors `u` and `v`.  The vertex order `origin, origin+u, origin+u+v,
/// origin+v` makes `u x v` the outward normal, as in `geomview.f`.
pub fn rectangle(
    origin: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    emissivity: f64,
    temperature: f64,
) -> SurfacePatch {
    let p1 = [origin[0] + u[0], origin[1] + u[1], origin[2] + u[2]];
    let p2 = [
        origin[0] + u[0] + v[0],
        origin[1] + u[1] + v[1],
        origin[2] + u[2] + v[2],
    ];
    let p3 = [origin[0] + v[0], origin[1] + v[1], origin[2] + v[2]];
    SurfacePatch::new(vec![origin, p1, p2, p3], emissivity, temperature)
}

/// Axis aligned unit square in a plane `z = const`, normal `+z`, optionally
/// rotated in its plane and with reversed (downward) orientation.
pub fn square_z(z: f64, center: [f64; 2], rotation: f64, upward: bool) -> Vec<[f64; 3]> {
    let (s, c) = rotation.sin_cos();
    let h = 0.5;
    let local = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let mut coords: Vec<[f64; 3]> = local
        .iter()
        .map(|[x, y]| [center[0] + c * x - s * y, center[1] + s * x + c * y, z])
        .collect();
    if !upward {
        coords.reverse();
    }
    coords
}

/// A closed unit cube `[0,1]^3` with all normals pointing **inward**, i.e. a
/// grey cavity.  The order of the faces does not matter.
pub fn unit_cube(emissivity: f64, temperature: f64) -> Vec<SurfacePatch> {
    let e = emissivity;
    let t = temperature;
    vec![
        // z = 0, normal +z
        rectangle([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], e, t),
        // z = 1, normal -z
        rectangle([0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], e, t),
        // x = 0, normal +x
        rectangle([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], e, t),
        // x = 1, normal -x
        rectangle([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], e, t),
        // y = 0, normal +y
        rectangle([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], e, t),
        // y = 1, normal -y
        rectangle([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], e, t),
    ]
}

/// Three mutually perpendicular unit squares forming a trihedral corner.
/// Normals point into the corner.
pub fn trihedral_corner() -> Vec<SurfacePatch> {
    vec![
        rectangle(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            0.8,
            500.0,
        ),
        rectangle(
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            0.8,
            500.0,
        ),
        rectangle(
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            0.8,
            500.0,
        ),
    ]
}

/// Two parallel unit squares that are offset in plane (so the analytic
/// shortcut does not apply).
pub fn offset_parallel_squares() -> Vec<SurfacePatch> {
    vec![
        rectangle(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            0.8,
            400.0,
        ),
        rectangle(
            [0.5, 0.0, 1.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            0.8,
            300.0,
        ),
    ]
}
