//! Crystal plasticity of `../src/umat_single_crystal.f` and
//! `../src/umat_single_crystal_creep.f`.
//!
//! Both routines use the same 18 crystallographic slip systems: the 12
//! octahedral `{111}<110>` systems followed by the 6 cubic `{100}<110>`
//! systems.  The resolved shear stress is
//!
//! ```text
//! tau_i = m_i : sigma ,   m_i = sym(n_i (x) l_i) ,
//! ```
//!
//! with the Schmid tensors normalised by `|n||l|`.
//!
//! # `SINGLE_CRYSTAL`
//!
//! Constants (21): `C1111, C1122, C1212`, then two families of nine
//! parameters (`ck, cn, c, d, phi, delta, r0, q, b`) for systems 1-12 and
//! 13-18.  The return mapping of the Fortran is a two-level active-set Newton
//! iteration on the slip increments `dg_i`, the isotropic hardening variables
//! `al1_i` and the kinematic variables `al2_i`.  The implementation follows the
//! same residuals, hardening matrix (`1` on the diagonal, `-0.1` inside each
//! family, zero between families) and state layout:
//!
//! * state 1-6: plastic strain,
//! * state 7-24: `q1 = -b q al1`,
//! * state 25-42: `q2 = -c al2`,
//! * state 43-60: accumulated slip `dg0`.
//!
//! # `SINGLE_CRYSTAL_CREEP`
//!
//! Constants (7): `C1111, C1122, C1212, ck, cn` for systems 1-12 and 13-18.
//! The flow rule is the power law `|tau_i| = ck_i (dg_i/dt)^(1/cn_i)`; the
//! return solves the 18 slip increments directly.  State 1-6 is the plastic
//! strain and 7-24 the accumulated slip.
//!
//! # Tangent
//!
//! The tangent is the numerical derivative of the converged return map in the
//! engineering Voigt convention of this crate.  It is the derivative of the
//! implemented algorithm and is verified against central differences; the
//! source's packed `ddsdde` is not reused because its shear convention differs.
//! Crystal plasticity is finite-strain in the source (Lagrange strain input,
//! PK2 output), so [`AdvancedMaterial::is_finite_strain`] is `true`.

use crate::voigt::{SHEAR_WEIGHT, mat_vec, numerical_tangent, rotate_d_matrix};
use crate::{
    AdvancedError, AdvancedMaterial, MaterialState, Strain6, Stress6, internal_get, internal_set,
};

/// The 18 slip systems of the Fortran comments: normal and direction.
const SLIP: [([f64; 3], [f64; 3]); 18] = [
    ([1.0, 1.0, 1.0], [1.0, -1.0, 0.0]),
    ([1.0, 1.0, 1.0], [1.0, 0.0, -1.0]),
    ([1.0, 1.0, 1.0], [0.0, 1.0, -1.0]),
    ([1.0, -1.0, 1.0], [0.0, 1.0, 1.0]),
    ([1.0, -1.0, 1.0], [1.0, 0.0, -1.0]),
    ([1.0, -1.0, 1.0], [1.0, 1.0, 0.0]),
    ([1.0, -1.0, -1.0], [0.0, 1.0, -1.0]),
    ([1.0, -1.0, -1.0], [1.0, 0.0, 1.0]),
    ([1.0, -1.0, -1.0], [1.0, 1.0, 0.0]),
    ([1.0, 1.0, -1.0], [0.0, 1.0, 1.0]),
    ([1.0, 1.0, -1.0], [1.0, 0.0, 1.0]),
    ([1.0, 1.0, -1.0], [1.0, -1.0, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, -1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, -1.0]),
    ([0.0, 0.0, 1.0], [1.0, 1.0, 0.0]),
    ([0.0, 0.0, 1.0], [1.0, -1.0, 0.0]),
];

/// One family of nine hardening/flow parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrystalSlipParameters {
    /// Reference slip rate coefficient `ck`.
    pub ck: f64,
    /// Rate exponent `cn`.
    pub cn: f64,
    /// Kinematic hardening coefficient `c`.
    pub c: f64,
    /// Kinematic saturation `d`.
    pub d: f64,
    /// Initial hardening fraction `phi`.
    pub phi: f64,
    /// Hardening saturation rate `delta`.
    pub delta: f64,
    /// Initial slip resistance `r0`.
    pub r0: f64,
    /// Isotropic hardening coefficient `q`.
    pub q: f64,
    /// Isotropic hardening interaction `b`.
    pub b: f64,
}

impl CrystalSlipParameters {
    fn from_row(row: &[f64]) -> Self {
        Self {
            ck: row[0],
            cn: row[1],
            c: row[2],
            d: row[3],
            phi: row[4],
            delta: row[5],
            r0: row[6],
            q: row[7],
            b: row[8],
        }
    }
}

/// Crystal-plasticity material (`SINGLE_CRYSTAL`).
#[derive(Debug, Clone, PartialEq)]
pub struct SingleCrystal {
    /// Cubic `C1111`.
    pub c1111: f64,
    /// Cubic `C1122`.
    pub c1122: f64,
    /// Cubic `C1212`.
    pub c1212: f64,
    /// Nine parameters for the 12 octahedral systems.
    pub octahedral: CrystalSlipParameters,
    /// Nine parameters for the 6 cubic systems.
    pub cubic: CrystalSlipParameters,
    /// Elastic stiffness in the global frame.
    elastic: [[f64; 6]; 6],
    /// Engineering Schmid vectors in the global frame.
    schmid: [[f64; 6]; 18],
    /// Orientation matrix (`None` = material axes).
    orientation: Option<[[f64; 3]; 3]>,
}

/// Crystal creep material (`SINGLE_CRYSTAL_CREEP`).
#[derive(Debug, Clone, PartialEq)]
pub struct SingleCrystalCreep {
    /// Cubic `C1111`.
    pub c1111: f64,
    /// Cubic `C1122`.
    pub c1122: f64,
    /// Cubic `C1212`.
    pub c1212: f64,
    /// `(ck, cn)` for the 12 octahedral systems.
    pub octahedral: (f64, f64),
    /// `(ck, cn)` for the 6 cubic systems.
    pub cubic: (f64, f64),
    /// Elastic stiffness in the global frame.
    elastic: [[f64; 6]; 6],
    /// Engineering Schmid vectors in the global frame.
    schmid: [[f64; 6]; 18],
    /// Orientation matrix (`None` = material axes).
    orientation: Option<[[f64; 3]; 3]>,
}

fn cubic_elastic(c1111: f64, c1122: f64, c1212: f64) -> [[f64; 6]; 6] {
    [
        [c1111, c1122, c1122, 0.0, 0.0, 0.0],
        [c1122, c1111, c1122, 0.0, 0.0, 0.0],
        [c1122, c1122, c1111, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, c1212, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, c1212, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, c1212],
    ]
}

fn slip_schmid() -> [[f64; 6]; 18] {
    let mut out = [[0.0; 6]; 18];
    for (slot, (normal, direction)) in SLIP.iter().enumerate() {
        let nn = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
        let dd = (direction[0] * direction[0]
            + direction[1] * direction[1]
            + direction[2] * direction[2])
            .sqrt();
        let n = [normal[0] / nn, normal[1] / nn, normal[2] / nn];
        let l = [direction[0] / dd, direction[1] / dd, direction[2] / dd];
        let m = [
            n[0] * l[0],
            n[1] * l[1],
            n[2] * l[2],
            0.5 * (n[0] * l[1] + n[1] * l[0]),
            0.5 * (n[0] * l[2] + n[2] * l[0]),
            0.5 * (n[1] * l[2] + n[2] * l[1]),
        ];
        out[slot] = [m[0], m[1], m[2], 2.0 * m[3], 2.0 * m[4], 2.0 * m[5]];
    }
    out
}

/// Rotate an engineering Voigt vector (tensor shear is halved internally).
fn rotate_engineering(r: &[[f64; 3]; 3], v: &[f64; 6]) -> [f64; 6] {
    let m = [
        [v[0], 0.5 * v[3], 0.5 * v[4]],
        [0.5 * v[3], v[1], 0.5 * v[5]],
        [0.5 * v[4], 0.5 * v[5], v[2]],
    ];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for a in 0..3 {
                for b in 0..3 {
                    out[i][j] += r[i][a] * m[a][b] * r[j][b];
                }
            }
        }
    }
    [
        out[0][0],
        out[1][1],
        out[2][2],
        2.0 * out[0][1],
        2.0 * out[0][2],
        2.0 * out[1][2],
    ]
}

fn rotate_schmid(schmid: &[[f64; 6]; 18], r: &[[f64; 3]; 3]) -> [[f64; 6]; 18] {
    let mut out = *schmid;
    for vector in &mut out {
        *vector = rotate_engineering(r, vector);
    }
    out
}

fn hardening_matrix() -> [[f64; 18]; 18] {
    let mut h = [[0.0; 18]; 18];
    for (i, row) in h.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = if i == j {
                1.0
            } else if (i < 12) == (j < 12) {
                -0.1
            } else {
                0.0
            };
        }
    }
    h
}

fn dot(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    let mut sum = 0.0;
    for (weight, (x, y)) in SHEAR_WEIGHT.iter().zip(a.iter().zip(b.iter())) {
        sum += weight * x * y;
    }
    sum
}

fn add_scaled(target: &mut [f64], source: &[f64; 6], scale: f64) {
    for (t, s) in target.iter_mut().zip(source.iter()) {
        *t += scale * s;
    }
}

fn validate_cubic(c1111: f64, c1122: f64, c1212: f64) -> Result<(), AdvancedError> {
    if !c1111.is_finite()
        || !c1122.is_finite()
        || !c1212.is_finite()
        || c1111 <= 0.0
        || c1212 <= 0.0
    {
        return Err(AdvancedError::InvalidParameter {
            name: "cubic elastic constants",
            value: c1111,
            reason: "C1111 and C1212 must be positive and all three finite",
        });
    }
    Ok(())
}

fn validate_params(p: &CrystalSlipParameters) -> Result<(), AdvancedError> {
    for (name, value) in [
        ("ck", p.ck),
        ("cn", p.cn),
        ("c", p.c),
        ("d", p.d),
        ("phi", p.phi),
        ("delta", p.delta),
        ("r0", p.r0),
        ("q", p.q),
        ("b", p.b),
    ] {
        if !value.is_finite() {
            return Err(AdvancedError::InvalidParameter {
                name,
                value,
                reason: "crystal slip parameters must be finite",
            });
        }
    }
    if p.cn <= 0.0 || p.c == 0.0 || p.b == 0.0 {
        return Err(AdvancedError::InvalidParameter {
            name: "crystal slip parameters",
            value: p.cn,
            reason: "cn must be positive and c/b must be non-zero",
        });
    }
    Ok(())
}

impl SingleCrystal {
    /// Build from the 21 `*USER MATERIAL` constants.
    ///
    /// # Errors
    /// [`AdvancedError::InvalidParameter`] for a wrong count or non-finite /
    /// non-positive constants.
    pub fn from_constants(constants: &[f64]) -> Result<Self, AdvancedError> {
        if constants.len() < 21 {
            return Err(AdvancedError::MissingData {
                what: "SINGLE_CRYSTAL needs 21 constants",
            });
        }
        validate_cubic(constants[0], constants[1], constants[2])?;
        let octahedral = CrystalSlipParameters::from_row(&constants[3..12]);
        let cubic = CrystalSlipParameters::from_row(&constants[12..21]);
        validate_params(&octahedral)?;
        validate_params(&cubic)?;
        Ok(Self {
            c1111: constants[0],
            c1122: constants[1],
            c1212: constants[2],
            octahedral,
            cubic,
            elastic: cubic_elastic(constants[0], constants[1], constants[2]),
            schmid: slip_schmid(),
            orientation: None,
        })
    }

    /// Build from a parsed `ccx_model::Material`.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let user = material
            .user_material
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*USER MATERIAL",
            })?;
        let mut constants = Vec::with_capacity(user.constants);
        for row in &user.table {
            for value in row {
                if constants.len() < user.constants {
                    constants.push(*value);
                }
            }
        }
        Self::from_constants(&constants)
    }

    /// Apply an `*ORIENTATION` matrix (columns are the local axes).
    #[must_use]
    pub fn with_orientation(mut self, r: [[f64; 3]; 3]) -> Self {
        self.elastic = rotate_d_matrix(&self.elastic, &r);
        self.schmid = rotate_schmid(&self.schmid, &r);
        self.orientation = Some(r);
        self
    }

    /// The active `*ORIENTATION`, if any.
    #[must_use]
    pub fn orientation(&self) -> Option<[[f64; 3]; 3]> {
        self.orientation
    }

    fn params(&self, i: usize) -> CrystalSlipParameters {
        if i < 12 { self.octahedral } else { self.cubic }
    }
}

impl SingleCrystal {
    #[allow(clippy::needless_range_loop)]
    fn run(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
        want_tangent: bool,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) || !dt.is_finite() || dt <= 0.0 {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let h = hardening_matrix();
        let params: Vec<_> = (0..18).map(|i| self.params(i)).collect();
        let ep0 = state.plastic_strain;
        let mut al10 = [0.0; 18];
        let mut al20 = [0.0; 18];
        let mut dg0 = [0.0; 18];
        for i in 0..18 {
            let q1 = internal_get(state, i);
            let q2 = internal_get(state, 18 + i);
            dg0[i] = internal_get(state, 36 + i);
            al10[i] = -q1 / (params[i].b * params[i].q);
            al20[i] = -q2 / params[i].c;
        }
        let mut ep = ep0;
        let mut ee = [0.0; 6];
        for i in 0..6 {
            ee[i] = strain[i] - ep[i];
        }
        let mut stress = mat_vec(&self.elastic, &ee);
        let mut tau = [0.0; 18];
        for i in 0..18 {
            tau[i] = dot(&self.schmid[i], &stress) - params[i].c * al20[i];
        }
        let mut htri = [0.0; 18];
        for i in 0..18 {
            let mut value = tau[i].abs() - params[i].r0;
            for j in 0..18 {
                value += h[i][j] * (-params[j].b * params[j].q * al10[j]);
            }
            htri[i] = value;
        }
        let mut active = [false; 18];
        let mut any = false;
        for i in 0..18 {
            active[i] = htri[i] > 0.0;
            any |= active[i];
        }
        if !any {
            let tangent = self.elastic;
            return (stress, tangent, true);
        }

        let mut al1 = al10;
        let mut al2 = al20;
        let mut dg = [0.0_f64; 18];
        let mut converged = false;
        for _major in 0..100 {
            for i in 0..6 {
                ee[i] = strain[i] - ep[i];
            }
            stress = mat_vec(&self.elastic, &ee);
            let mut q1 = [0.0; 18];
            let mut q2 = [0.0; 18];
            for i in 0..18 {
                q1[i] = -params[i].b * params[i].q * al1[i];
                q2[i] = -params[i].c * al2[i];
            }
            for i in 0..18 {
                tau[i] = dot(&self.schmid[i], &stress) + q2[i];
            }
            let mut sign = [0.0; 18];
            for i in 0..18 {
                sign[i] = if tau[i] < 0.0 { -1.0 } else { 1.0 };
                let rate = (dg[i] / dt).powf(1.0 / params[i].cn);
                let mut value = tau[i].abs() - params[i].r0 - params[i].ck * rate;
                for j in 0..18 {
                    value += h[i][j] * q1[j];
                }
                htri[i] = value;
            }
            let mut cphi = [0.0; 18];
            for i in 0..18 {
                cphi[i] = params[i].phi
                    + (1.0 - params[i].phi) * (-params[i].delta * (dg0[i] + dg[i])).exp();
            }

            // Minor loop: active-set Newton on the slip increments.
            let mut inner_ok = false;
            for _minor in 0..100 {
                let mut r = [0.0; 42];
                for i in 0..6 {
                    r[i] = ep0[i] - ep[i];
                }
                for i in 0..18 {
                    r[6 + 2 * i] = al10[i] - al1[i];
                    r[7 + 2 * i] = al20[i] - al2[i];
                }
                for i in 0..18 {
                    if !active[i] {
                        continue;
                    }
                    add_scaled(&mut r[..6], &self.schmid[i], sign[i] * dg[i]);
                    r[6 + 2 * i] += (1.0 - params[i].b * al1[i]) * dg[i];
                    r[7 + 2 * i] += (cphi[i] * sign[i] - params[i].d * al2[i]) * dg[i];
                }
                let mut max_htri = 0.0_f64;
                for i in 0..18 {
                    if active[i] {
                        max_htri = max_htri.max(htri[i]);
                    }
                }
                let mut norm2 = 0.0;
                for i in 0..6 {
                    norm2 += r[i] * r[i];
                }
                for i in 0..18 {
                    if active[i] {
                        norm2 += r[6 + 2 * i] * r[6 + 2 * i] + r[7 + 2 * i] * r[7 + 2 * i];
                    }
                }
                if max_htri <= 1.0e-5 && norm2.sqrt() <= 1.0e-10 {
                    inner_ok = true;
                    break;
                }
                let xmc: Vec<[f64; 6]> = (0..18)
                    .map(|i| mat_vec(&self.elastic, &self.schmid[i]))
                    .collect();
                let index: Vec<usize> = (0..18).filter(|&i| active[i]).collect();
                let n = index.len();
                let mut gl = vec![vec![0.0; n]; n];
                let mut aux = [0.0; 18];
                for i in 0..18 {
                    if active[i] {
                        aux[i] = (params[i].q + q1[i]) / (1.0 / params[i].b + dg[i]);
                    }
                }
                for (row, &i) in index.iter().enumerate() {
                    for (col, &j) in index.iter().enumerate() {
                        let base =
                            dot(&self.schmid[i], &xmc[j]) * sign[i] * sign[j] + h[i][j] * aux[j];
                        let mut value = base;
                        if i == j {
                            value += (cphi[j] * params[j].c + params[j].d * q2[j] * sign[j])
                                / (1.0 + dg[j] * params[j].d);
                            let gamma = if dg[i] > 0.0 { dg[i] } else { 1.0e-10 };
                            value += (gamma / dt).powf(1.0 / params[i].cn - 1.0) * params[i].ck
                                / (params[i].cn * dt);
                        }
                        gl[row][col] = value;
                    }
                }
                let mut gr = vec![0.0; n];
                for (row, &i) in index.iter().enumerate() {
                    let mut value = htri[i];
                    for j in 0..6 {
                        value -= xmc[i][j] * sign[i] * r[j];
                    }
                    for j in 0..18 {
                        value -= h[i][j] * params[j].q / (1.0 / params[j].b + dg[j]) * r[6 + 2 * j];
                    }
                    value -= params[i].c * sign[i] / (1.0 + dg[i] * params[i].d) * r[7 + 2 * i];
                    // The Fortran subtracts the shear plastic rows a second time.
                    for j in 3..6 {
                        value -= xmc[i][j] * sign[i] * r[j];
                    }
                    gr[row] = value;
                }
                let Some(ddg_active) = solve_dense(&gl, &gr) else {
                    return (stress, self.elastic, false);
                };
                let mut ddg = [0.0; 18];
                for (slot, &i) in index.iter().enumerate() {
                    ddg[i] = ddg_active[slot];
                }
                let mut changed = false;
                for i in 0..18 {
                    if active[i] && dg[i] + ddg[i] < 0.0 {
                        active[i] = false;
                        dg[i] = 0.0;
                        al1[i] = al10[i];
                        al2[i] = al20[i];
                        changed = true;
                    }
                }
                if changed {
                    continue;
                }
                for i in 0..18 {
                    if !active[i] {
                        continue;
                    }
                    add_scaled(&mut r[..6], &self.schmid[i], sign[i] * ddg[i]);
                    r[6 + 2 * i] += (1.0 - params[i].b * al1[i]) * ddg[i];
                    r[7 + 2 * i] += (cphi[i] * sign[i] - params[i].d * al2[i]) * ddg[i];
                }
                for i in 0..6 {
                    ep[i] += r[i];
                }
                for i in 0..18 {
                    if active[i] {
                        al1[i] += r[6 + 2 * i] / (1.0 + params[i].b * dg[i]);
                        al2[i] += r[7 + 2 * i] / (1.0 + params[i].d * dg[i]);
                        dg[i] += ddg[i];
                    }
                }
            }
            if inner_ok {
                converged = true;
                break;
            }
        }
        if !converged {
            eprintln!("crystal not converged: htri={:?} dg={:?}", htri, dg);
            return (stress, self.elastic, false);
        }

        // Recompute the final stress/state at the converged slip.
        for i in 0..6 {
            ee[i] = strain[i] - ep[i];
        }
        stress = mat_vec(&self.elastic, &ee);
        let mut q1 = [0.0; 18];
        let mut q2 = [0.0; 18];
        for i in 0..18 {
            q1[i] = -params[i].b * params[i].q * al1[i];
            q2[i] = -params[i].c * al2[i];
        }
        state.plastic_strain = ep;
        let mut eq = 0.0;
        for i in 0..18 {
            internal_set(state, i, q1[i]);
            internal_set(state, 18 + i, q2[i]);
            internal_set(state, 36 + i, dg0[i] + dg[i]);
            eq += dg[i];
        }
        state.eq_plastic += eq;
        let tangent = if want_tangent {
            numerical_tangent(|e, st| self.run(e, st, dt, false).0, strain, state)
        } else {
            self.elastic
        };
        (stress, tangent, true)
    }
}

impl AdvancedMaterial for SingleCrystal {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        self.run(strain, state, dt, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "SINGLE_CRYSTAL"
    }
}

impl SingleCrystalCreep {
    /// Build from the 7 `*USER MATERIAL` constants.
    pub fn from_constants(constants: &[f64]) -> Result<Self, AdvancedError> {
        if constants.len() < 7 {
            return Err(AdvancedError::MissingData {
                what: "SINGLE_CRYSTAL_CREEP needs 7 constants",
            });
        }
        validate_cubic(constants[0], constants[1], constants[2])?;
        let octahedral = (constants[3], constants[4]);
        let cubic = (constants[5], constants[6]);
        if !octahedral.0.is_finite()
            || !octahedral.1.is_finite()
            || !cubic.0.is_finite()
            || !cubic.1.is_finite()
            || octahedral.1 <= 0.0
            || cubic.1 <= 0.0
        {
            return Err(AdvancedError::InvalidParameter {
                name: "creep slip constants",
                value: octahedral.0,
                reason: "ck must be finite and cn positive for both families",
            });
        }
        Ok(Self {
            c1111: constants[0],
            c1122: constants[1],
            c1212: constants[2],
            octahedral,
            cubic,
            elastic: cubic_elastic(constants[0], constants[1], constants[2]),
            schmid: slip_schmid(),
            orientation: None,
        })
    }

    /// Build from a parsed material.
    pub fn from_material(material: &ccx_model::Material) -> Result<Self, AdvancedError> {
        let user = material
            .user_material
            .as_ref()
            .ok_or(AdvancedError::MissingData {
                what: "*USER MATERIAL",
            })?;
        let mut constants = Vec::with_capacity(user.constants);
        for row in &user.table {
            for value in row {
                if constants.len() < user.constants {
                    constants.push(*value);
                }
            }
        }
        Self::from_constants(&constants)
    }

    /// Apply an `*ORIENTATION` matrix.
    #[must_use]
    pub fn with_orientation(mut self, r: [[f64; 3]; 3]) -> Self {
        self.elastic = rotate_d_matrix(&self.elastic, &r);
        self.schmid = rotate_schmid(&self.schmid, &r);
        self.orientation = Some(r);
        self
    }

    fn params(&self, i: usize) -> (f64, f64) {
        if i < 12 { self.octahedral } else { self.cubic }
    }
}

impl SingleCrystalCreep {
    #[allow(clippy::needless_range_loop)]
    fn run(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
        want_tangent: bool,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        if strain.iter().any(|v| !v.is_finite()) || !dt.is_finite() || dt <= 0.0 {
            return ([0.0; 6], [[0.0; 6]; 6], false);
        }
        let ep0 = state.plastic_strain;
        let mut dg = [0.0_f64; 18];
        let mut ep = ep0;
        let mut stress = [0.0; 6];
        let mut converged = false;
        for iteration in 0..100 {
            let mut ee = [0.0; 6];
            for i in 0..6 {
                ee[i] = strain[i] - ep[i];
            }
            stress = mat_vec(&self.elastic, &ee);
            let mut tau = [0.0; 18];
            let mut sign = [0.0; 18];
            let mut htri = [0.0; 18];
            for i in 0..18 {
                tau[i] = dot(&self.schmid[i], &stress);
                sign[i] = if tau[i] < 0.0 { -1.0 } else { 1.0 };
                let (ck, cn) = self.params(i);
                let gamma = if dg[i].abs() > 1.0e-30_f64 {
                    dg[i]
                } else {
                    1.0e-30
                };
                htri[i] = tau[i].abs() - ck * (gamma / dt).powf(1.0 / cn);
            }
            if iteration > 0 && htri.iter().all(|v| v.abs() <= 1.0e-3) {
                converged = true;
                break;
            }
            let mut r = [0.0; 6];
            for i in 0..6 {
                r[i] = ep0[i] - ep[i];
            }
            for i in 0..18 {
                add_scaled(&mut r[..6], &self.schmid[i], sign[i] * dg[i]);
            }
            let xmc: Vec<[f64; 6]> = (0..18)
                .map(|i| mat_vec(&self.elastic, &self.schmid[i]))
                .collect();
            let mut gl = vec![vec![0.0; 18]; 18];
            for i in 0..18 {
                for j in 0..18 {
                    gl[i][j] = dot(&self.schmid[i], &xmc[j]) * sign[i] * sign[j];
                }
                let (ck, cn) = self.params(i);
                let gamma = if dg[i] > 1.0e-30 { dg[i] } else { 1.0e-30 };
                gl[i][i] += (gamma / dt).powf(1.0 / cn - 1.0) * ck / (cn * dt);
            }
            let mut gr = vec![0.0; 18];
            for i in 0..18 {
                let mut value = htri[i];
                for j in 0..6 {
                    value -= xmc[i][j] * sign[i] * r[j];
                }
                for j in 3..6 {
                    value -= xmc[i][j] * sign[i] * r[j];
                }
                gr[i] = value;
            }
            let Some(ddg) = solve_dense(&gl, &gr) else {
                return (stress, self.elastic, false);
            };
            for i in 0..6 {
                ep[i] += r[i];
                for j in 0..18 {
                    ep[i] += self.schmid[j][i] * sign[j] * ddg[j];
                }
            }
            for i in 0..18 {
                dg[i] = (dg[i] + ddg[i]).max(0.0);
            }
        }
        if !converged {
            return (stress, self.elastic, false);
        }
        let mut ee = [0.0; 6];
        for i in 0..6 {
            ee[i] = strain[i] - ep[i];
        }
        stress = mat_vec(&self.elastic, &ee);
        state.plastic_strain = ep;
        let mut eq = 0.0;
        for i in 0..18 {
            let dg0 = internal_get(state, i) + dg[i];
            internal_set(state, i, dg0);
            eq += dg[i];
        }
        state.eq_plastic += eq;
        let tangent = if want_tangent {
            numerical_tangent(|e, st| self.run(e, st, dt, false).0, strain, state)
        } else {
            self.elastic
        };
        (stress, tangent, true)
    }
}

impl AdvancedMaterial for SingleCrystalCreep {
    fn update(
        &self,
        strain: &Strain6,
        state: &mut MaterialState,
        dt: f64,
    ) -> (Stress6, [[f64; 6]; 6], bool) {
        self.run(strain, state, dt, true)
    }

    fn is_finite_strain(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "SINGLE_CRYSTAL_CREEP"
    }
}

/// Solve a dense system with partial pivoting.
fn solve_dense(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut m = a.to_vec();
    let mut x = b.to_vec();
    for col in 0..n {
        let mut pivot = col;
        let mut best = m[col][col].abs();
        for (row, values) in m.iter().enumerate().skip(col + 1) {
            if values[col].abs() > best {
                best = values[col].abs();
                pivot = row;
            }
        }
        if !best.is_finite() || best <= f64::MIN_POSITIVE {
            return None;
        }
        if pivot != col {
            m.swap(col, pivot);
            x.swap(col, pivot);
        }
        let diagonal = m[col][col];
        for value in m[col].iter_mut().skip(col) {
            *value /= diagonal;
        }
        x[col] /= diagonal;
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = m[row][col];
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                m[row][k] -= factor * m[col][k];
            }
            x[row] -= factor * x[col];
        }
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}
