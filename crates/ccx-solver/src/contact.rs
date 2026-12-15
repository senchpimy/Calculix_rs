//! Contact pairs of a [`ccx_model::Model`] mapped to `ccx-contact`.
//!
//! Mapping (source: `../src/contactpairs.f`, `surfacebehaviors.f`,
//! `frictions.f`, `getcontactparams.f`)
//! --------------------------------------------------------------------
//!
//! | deck | model field | contact object |
//! |---|---|---|
//! | `*SURFACE, TYPE=NODE` slave | [`ccx_model::Surface::nodes`] | [`ccx_contact::ContactPairDefinition::slave_nodes`] |
//! | `*SURFACE` (element faces) slave | [`ccx_model::Surface::faces`] | [`ccx_contact::FaceContactPair::slave`] |
//! | `*SURFACE` master | faces expanded with [`ccx_contact::surface_face_nodes`] | [`ccx_contact::MasterSurface`] |
//! | `*CONTACT PAIR, TYPE=NODE TO SURFACE` | [`ccx_model::ContactType::NodeToSurface`] | [`ccx_contact::evaluate`] |
//! | `*CONTACT PAIR, TYPE=SURFACE TO SURFACE` | `SurfaceToSurface` | [`ccx_contact::evaluate_face_to_face`] |
//! | `*CONTACT PAIR, TYPE=MORTAR` | `Mortar` | [`ccx_contact::evaluate_mortar`] |
//! | `*CONTACT PAIR, TYPE=MASSLESS` | `Massless` | [`ccx_contact::evaluate_massless`] (penalty fallback) |
//! | `*SURFACE INTERACTION` + `*FRICTION` | [`ccx_model::Friction`] | `friction` / `tangential_penalty` |
//! | `*SURFACE INTERACTION` + `*GAP CONDUCTANCE` | [`ccx_model::GapConductance`] | `thermal_conductance` (only used by the thermal driver) |
//!
//! Pressure-overclosure
//! --------------------
//! `*SURFACE BEHAVIOR` is read from the interaction of the pair when the
//! parser stored it (`ccx_model::SurfaceBehavior`).  The mapping follows
//! `../src/surfacebehaviors.f` / `getcontactparams.f`:
//!
//! | `PRESSURE-OVERCLOSURE` | model | runtime |
//! |---|---|---|
//! | `LINEAR` / `HARD` | `k` (field 1), `c0coef` (field 3) | `K = k`, `max_gap = c0coef·sqrt(a_p)` |
//! | `TIED` | `k` | [`ccx_contact::ContactFormulation::Tied`] |
//! | `EXPONENTIAL` | `c0`, `p0` (fields 1, 2) | `p0`, `beta = ln(100)/c0`, `max_gap = c0` |
//! | `TABULAR` | table `(pressure, overclosure, temperature)` | slope of the first non-zero row, `max_gap` = largest overclosure |
//!
//! Defaults when the card or a field is missing are exactly those of
//! `surfacebehaviors.f`: `K = 50·E_master`, `c0coef = 1e-3`, tension
//! `= E_master/70000`.
//!
//! Deviations (documented): the exponential law is passed as `beta` to
//! [`ccx_contact::ContactOptions::exponential`] /
//! [`ccx_contact::FaceContactOptions::exponential`] (`p = p0 A exp(beta d)`),
//! and the tabular branch is represented by its first secant slope. Both keep
//! the card's `c0`/table scale instead of the old hard-coded `50·E`.
//!
//! `normal_penalty` of the node-to-surface formulation is the nodal spring
//! stiffness `K * a_p` (the crate contract); `a_p` is the mean of the
//! tributary areas of the slave nodes.  The face-to-face and mortar
//! formulations take `K` itself (pressure per length).
//!
//! Active set
//! ----------
//! [`ContactRuntime::evaluate`] recomputes the active set on the current
//! displacements every time it is called, which is what the Newton driver
//! needs: a node enters contact when its gap becomes positive and leaves it
//! when it separates.  The returned [`ContactForces`] are the external
//! contact forces on the nodes and the full tangent `d(force)/d(u)`.
//!
//! *ADJUST
//! -------
//! `*CONTACT PAIR, ADJUST=<tol>` shifts the slave nodes onto the master
//! surface once, before the first step (`adjustcontactnodes.f`).  The nodes
//! are moved in the runtime coordinate table used by the contact evaluation;
//! the reference geometry of the continuum elements is unchanged, which is
//! the documented approximation (CalculiX also shifts the element
//! coordinates and therefore introduces the corresponding initial strain).

use ccx_contact::{
    ContactFormulation, ContactOptions, ContactPairDefinition, ContactState, FaceContactOptions,
    FaceContactPair, MasterSurface,
};
use ccx_model::{ContactType, ElementType, FaceLabel, Model, PressureOverclosure, Procedure};

use crate::SolveError;

/// Pressure-overclosure law resolved from `*SURFACE BEHAVIOR`
/// (`../src/surfacebehaviors.f`).
#[derive(Debug, Clone, Copy)]
struct ContactLaw {
    /// `K` (pressure per length) for the linear law, or `p0` (pressure at
    /// zero clearance) for the exponential law.
    k: f64,
    /// Activation clearance `c0coef·sqrt(a_p)` (node-to-surface).
    max_gap: f64,
    /// Arctan smoothing (linear law with tension).
    smoothing: bool,
    /// `*PRESSURE-OVERCLOSURE=EXPONENTIAL`: `beta = ln(100)/c0`.
    exponential: Option<f64>,
    /// `PRESSURE-OVERCLOSURE=TIED`: use the tied formulation.
    tied: bool,
}

/// Resolve the contact law of one pair.
///
/// `young` is the master material's Young modulus, `area` the mean slave
/// tributary area (node-to-surface only).
fn contact_law(model: &Model, interaction: &str, young: f64, area: f64) -> ContactLaw {
    // `surfacebehaviors.f` defaults for a HARD/LINEAR surface without data.
    let linear_k = |k: Option<f64>| match k {
        Some(value) if value.is_finite() && value > 0.0 => value,
        _ => 50.0 * young,
    };
    let max_gap = |c0coef: Option<f64>| {
        let coefficient = match c0coef {
            Some(value) if value.is_finite() && value > 0.0 => value,
            _ => 1.0e-3,
        };
        coefficient * area.max(f64::MIN_POSITIVE).sqrt()
    };
    let behavior = model
        .interaction(interaction)
        .and_then(|value| value.surface_behavior.as_ref());
    let Some(behavior) = behavior else {
        return ContactLaw {
            k: linear_k(None),
            max_gap: max_gap(None),
            smoothing: false,
            exponential: None,
            tied: false,
        };
    };
    match behavior.pressure_overclosure {
        PressureOverclosure::Linear | PressureOverclosure::Hard => ContactLaw {
            k: linear_k(behavior.k),
            max_gap: max_gap(behavior.c0coef),
            smoothing: false,
            exponential: None,
            tied: false,
        },
        PressureOverclosure::Tied => ContactLaw {
            k: linear_k(behavior.k),
            max_gap: max_gap(behavior.c0coef),
            smoothing: false,
            exponential: None,
            tied: true,
        },
        PressureOverclosure::Exponential => {
            // `p = p0 exp(beta d)`, `beta = ln(100)/c0`
            // (`surfacebehaviors.f` lines 148-153); the spring exists for
            // `d >= -c0`. `k` carries `p0` and `exponential` carries `beta`.
            let (p0, beta, c0) = match (behavior.p0, behavior.c0) {
                (Some(p0), Some(c0))
                    if p0.is_finite() && p0 > 0.0 && c0.is_finite() && c0 > 0.0 =>
                {
                    (p0, 100.0_f64.ln() / c0, c0)
                }
                _ => (50.0 * young, 100.0_f64.ln() / 1.0e-3, 1.0e-3),
            };
            ContactLaw {
                k: p0,
                max_gap: c0,
                smoothing: false,
                exponential: Some(beta),
                tied: false,
            }
        }
        PressureOverclosure::Tabular => {
            // First row with a positive overclosure and pressure gives the
            // secant stiffness; the largest overclosure bounds the table.
            let mut k = 50.0 * young;
            let mut overclosure: Option<f64> = None;
            for row in &behavior.table {
                let pressure = row.first().copied().unwrap_or(0.0);
                let d = row.get(1).copied().unwrap_or(0.0);
                if pressure > 0.0 && d > 0.0 {
                    k = pressure / d;
                    break;
                }
            }
            for row in &behavior.table {
                let d = row.get(1).copied().unwrap_or(0.0);
                if d > 0.0 {
                    overclosure = Some(overclosure.map_or(d, |value| value.max(d)));
                }
            }
            ContactLaw {
                k,
                max_gap: overclosure.unwrap_or_else(|| max_gap(behavior.c0coef)),
                smoothing: false,
                exponential: None,
                tied: false,
            }
        }
    }
}

/// Contact forces and tangent of one evaluation.
#[derive(Debug, Clone, Default)]
pub struct ContactForces {
    /// External contact force per node (`sum` over all blocks).
    pub node_forces: Vec<(usize, [f64; 3])>,
    /// Tangent rows `(row node, column node, dF_row/dU_col)`.
    pub tangent: Vec<(usize, usize, [[f64; 3]; 3])>,
    /// Highest penetration over all active contact points (diagnostics).
    pub max_gap: f64,
}

struct NodePair {
    definition: ContactPairDefinition,
    options: ContactOptions,
    /// Reference nodal spring stiffness `K * a_p` and stick stiffness
    /// `stick_slope * a_p`; explicit dynamics rescales them with the current
    /// tributary slave area (`gencontelem_n2f.f` lines 405-420, 813).
    base_normal_penalty: f64,
    base_tangential_penalty: f64,
    reference_area: f64,
    /// Slave surface faces used to recompute `springarea(1)` on the deformed
    /// configuration (`gencontelem_n2f.f` lines 405-420, 813).
    area_faces: Vec<Vec<usize>>,
    /// Arctan smoothing length `eps = tension * pi / K` of the node-to-surface
    /// linear pressure-overclosure law (`springforc_n2f.f` lines 321-324).
    smoothing_eps: Option<f64>,
    slave_name: String,
    master_name: String,
}

struct FacePair {
    definition: FaceContactPair,
    options: FaceContactOptions,
    formulation: ContactFormulation,
    /// Source-faithful clipped integration points for explicit
    /// `SURFACE TO SURFACE` contact (`gencontelem_f2f.f`).
    source_face: Option<crate::source_face::SourceFaceRuntime>,
    /// Persistent `smscale` factors of `calcstabletimeinccont.f`.
    source_scaling: Vec<f64>,
    /// Previous number of generated contact springs (`ncontacts`).
    source_previous_count: usize,
    /// `true` when the last `calcstabletimeinccont.f` call activated the
    /// selective spring scaling (`mscalmethod == 2/3`).
    source_scaling_active: bool,
    slave_name: String,
    master_name: String,
}

enum RuntimePair {
    Node(NodePair),
    Face(FacePair),
}

/// Persistent contact state of a job.
pub struct ContactRuntime {
    pairs: Vec<RuntimePair>,
    /// One contact state per pair (each holds one pair).
    states: Vec<ContactState>,
    /// Contact coordinates, possibly shifted by `*ADJUST`.
    coords: Vec<[f64; 3]>,
    /// Blocks of the most recent evaluation (for `*CONTACT PRINT`/FRD output).
    last_blocks: Vec<ccx_contact::ContactBlock>,
    /// `(slave surface, master surface)` names in pair order.
    pair_names: Vec<(String, String)>,
    /// Re-pair the face-based pairs on `coords + u` at every evaluation
    /// (large sliding / explicit dynamics). Enabled by the dynamic driver
    /// through [`ContactRuntime::set_deformed_pairing`].
    deformed_pairing: bool,
}

impl std::fmt::Debug for ContactRuntime {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContactRuntime")
            .field("pairs", &self.pairs.len())
            .finish()
    }
}

impl ContactRuntime {
    /// Number of contact pairs.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// True when the model has no contact pairs.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// Contact coordinates (reference coordinates after `*ADJUST`).
    pub fn coords(&self) -> &[[f64; 3]] {
        &self.coords
    }

    /// `(slave, master)` surface names of every pair.
    pub fn pair_names(&self) -> &[(String, String)] {
        &self.pair_names
    }

    /// Contact output of the most recent [`ContactRuntime::evaluate`].
    ///
    /// The blocks are retained per pair, exactly as `ccx_contact` produced
    /// them, so `*CONTACT PRINT` and the FRD `CONTACT` block can be built
    /// after the increment converged (`printoutcontact.f`, `frd.c`).
    /// Regenerate the source face-to-face springs at the start of an explicit
    /// increment (`gencontelem_f2f.f`) and apply the selective spring scaling
    /// of `calcstabletimeinccont.f`.
    pub fn prepare_source_faces(
        &mut self,
        displacements: &[[f64; 3]],
        node_mass: &[f64],
        dtset: Option<f64>,
    ) {
        for pair in &mut self.pairs {
            let RuntimePair::Face(pair) = pair else {
                continue;
            };
            let eligible = pair.formulation == ContactFormulation::SurfaceToSurface
                && pair.options.friction.unwrap_or(0.0) == 0.0
                && pair.options.damping.is_none()
                && pair.options.thermal_conductance.is_none()
                && pair.options.exponential.is_none()
                && !pair.options.axisymmetric
                && pair
                    .definition
                    .slave
                    .faces
                    .iter()
                    .all(|(nodes, _)| matches!(nodes.len(), 4 | 8))
                && pair
                    .definition
                    .master
                    .faces
                    .iter()
                    .all(|(nodes, _)| matches!(nodes.len(), 4 | 8));
            if !eligible {
                pair.source_face = None;
                continue;
            }
            if let Some(mut source) = crate::source_face::SourceFaceRuntime::generate(
                &pair.definition,
                &self.coords,
                displacements,
                node_mass,
                pair.options.normal_penalty,
            ) {
                let count = source.len();
                if count > pair.source_previous_count {
                    let (active, factors) = source.scaling_factors(dtset);
                    pair.source_scaling_active = active;
                    pair.source_scaling = factors;
                }
                if pair.source_scaling_active {
                    source.apply_scaling_factors(&pair.source_scaling);
                }
                pair.source_previous_count = count;
                pair.source_face = Some(source);
            } else {
                pair.source_face = None;
                pair.source_previous_count = 0;
                pair.source_scaling.clear();
                pair.source_scaling_active = false;
            }
        }
    }

    pub fn output(&self) -> ccx_contact::ContactOutput {
        let mut output = ccx_contact::ContactOutput::from_blocks(&self.last_blocks);
        // Node-to-surface blocks carry a nodal force rather than a stress in
        // `ccx-contact` (`ContactBlock::area` is `None`).  CalculiX outputs
        // `cstr(4:6) = force / springarea(1)` (`springforc_n2f.f` lines
        // 388, 496-499, 514-519), with the shear sign of the force the spring
        // applies to the master (`+ftrial`) and `CSLIP` as the total relative
        // tangential displacement `t` (`cstr(2:3)`), not the plastic slip.
        for pair_output in &mut output.pairs {
            let Some(index) = self
                .pairs
                .iter()
                .position(|_| true)
                .map(|_| pair_output.pair)
            else {
                continue;
            };
            let Some(RuntimePair::Node(pair)) = self.pairs.get(index) else {
                continue;
            };
            let scale = if pair.base_normal_penalty > 0.0 {
                pair.options.normal_penalty / pair.base_normal_penalty
            } else {
                1.0
            };
            let area = pair.reference_area * scale;
            if !(area.is_finite() && area > 0.0) {
                continue;
            }
            for node in &mut pair_output.nodes {
                let Some(si) = pair
                    .definition
                    .slave_nodes
                    .iter()
                    .position(|&candidate| candidate == node.node)
                else {
                    continue;
                };
                let Some(state) = self
                    .states
                    .get(index)
                    .and_then(|states| states.pairs.first())
                    .and_then(|states| states.get(si))
                else {
                    continue;
                };
                let (t1, t2) = tangent_basis(state.normal);
                let tangential = state.tangential;
                node.slip = [
                    tangential[0] * t1[0] + tangential[1] * t1[1] + tangential[2] * t1[2],
                    tangential[0] * t2[0] + tangential[1] * t2[1] + tangential[2] * t2[2],
                ];
                node.area = area;
                node.pressure /= area;
                node.shear = [-node.shear[0] / area, -node.shear[1] / area];
            }
        }
        output
    }

    /// Contact blocks of the most recent evaluation (the massless/proximal
    /// operator consumes `ContactBlock::node_weights` directly).
    pub fn blocks(&self) -> &[ccx_contact::ContactBlock] {
        &self.last_blocks
    }

    /// Largest contact diagonal stiffness at every node after evaluating the
    /// active contact blocks at `displacements` (`contact_diagonal_stiffness`).
    /// The explicit dynamic driver uses it for the stable increment.
    pub fn diagonal_stiffness(
        &mut self,
        displacements: &[[f64; 3]],
    ) -> Result<Vec<f64>, SolveError> {
        self.evaluate(displacements)?;
        Ok(ccx_contact::contact_diagonal_stiffness(
            &self.last_blocks,
            self.coords.len(),
        ))
    }

    /// Contact-limited explicit stable increment, `2 min sqrt(m_i/k_i)`.
    ///
    /// `mass` is the nodal mass (one entry per model node) used by the
    /// central-difference driver. The contact stiffness is taken from the
    /// most recent [`ContactRuntime::evaluate`] blocks
    /// ([`ccx_contact::contact_diagonal_stiffness`]); `None` when no contact
    /// is active. The dynamic driver can use
    /// `dt = min(model_dt, contact_stable_increment)` or the same value for
    /// selective mass scaling (`calcstabletimeincvol.f`).
    pub fn contact_stable_increment(&self, mass: &[f64]) -> Option<f64> {
        let diagonal = ccx_contact::contact_diagonal_stiffness(&self.last_blocks, mass.len());
        let mut stable = f64::INFINITY;
        for (node, &k) in diagonal.iter().enumerate() {
            let m = mass.get(node).copied().unwrap_or(0.0);
            if k > 0.0 && m > 0.0 {
                stable = stable.min(2.0 * (m / k).sqrt());
            }
        }
        if stable.is_finite() {
            Some(stable)
        } else {
            None
        }
    }

    /// Contact-limited explicit stable increment of
    /// `../src/calcstabletimeinccont.f`.
    ///
    /// One contact element is generated per active node-to-surface slave node
    /// or per face-to-face integration point.  Its nodal masses `xmacont` are
    /// the maximum mass diagonal entries over the unconstrained translational
    /// dofs (`adb` of `mafillsm.f`), averaged separately over master and
    /// slave nodes and halved for the linear penalty law.  The returned value
    /// includes the `0.8` safety factor of `calcstabletimeinccont.f`.
    pub fn explicit_stable_increment_source(
        &self,
        model: &Model,
        node_mass: &[f64],
        alpha: f64,
        displacements: &[[f64; 3]],
    ) -> Option<f64> {
        let bet = (1.0 - alpha) * (1.0 - alpha) / 4.0;
        let gam = 0.5 - alpha;
        // `calcstabletimeinccont.f` lines 50-57 with damping = 0.
        let critom = 0.98 * (2.0 * (gam + 2.0 * alpha * (gam - bet))).sqrt()
            / (gam + 2.0 * alpha * (gam - bet));
        let safefac = 0.8;
        let mut dtcont = f64::INFINITY;
        for block in &self.last_blocks {
            let Some(pair) = self.pairs.get(block.pair) else {
                continue;
            };
            let (xk, slave_nodes, master_nodes, springfac) = match pair {
                RuntimePair::Node(pair) => {
                    // `springforc_n2f.f` uses `xk = elcon(2) * springarea(1)`;
                    // `pair.options.normal_penalty` has already been refreshed
                    // to the current tributary area by the evaluation.
                    let _ = (model, displacements);
                    (
                        pair.options.normal_penalty,
                        vec![block.slave],
                        block.master_nodes.clone(),
                        1.0,
                    )
                }
                RuntimePair::Face(pair) => {
                    let area = block.area.unwrap_or(0.0);
                    let mut slave = Vec::new();
                    for &(node, _weight) in &block.node_weights {
                        if !block.master_nodes.contains(&node) {
                            slave.push(node);
                        }
                    }
                    slave.sort_unstable();
                    slave.dedup();
                    (
                        pair.options.normal_penalty * area,
                        slave,
                        block.master_nodes.clone(),
                        0.1,
                    )
                }
            };
            if !(xk.is_finite() && xk > 0.0) {
                continue;
            }
            let slave_mass: f64 = slave_nodes
                .iter()
                .map(|&node| node_mass.get(node).copied().unwrap_or(0.0))
                .sum();
            let master_mass: f64 = master_nodes
                .iter()
                .map(|&node| node_mass.get(node).copied().unwrap_or(0.0))
                .sum();
            if slave_mass <= 0.0 && master_mass <= 0.0 {
                continue;
            }
            let mut springms = if slave_nodes.is_empty() {
                0.0
            } else {
                slave_mass / slave_nodes.len() as f64
            };
            let mut springmm = if master_nodes.is_empty() {
                0.0
            } else {
                master_mass / master_nodes.len() as f64
            };
            if springmm <= 0.0 {
                springmm = springms;
            } else if springms <= 0.0 {
                springms = springmm;
            }
            if springmm <= 0.0 || springms <= 0.0 {
                continue;
            }
            springmm *= 0.5;
            springms *= 0.5;
            let raw =
                springfac * critom * ((springmm * springms) / ((springmm + springms) * xk)).sqrt();
            if raw.is_finite() && raw > 0.0 {
                dtcont = dtcont.min(raw);
            }
        }
        if dtcont.is_finite() {
            Some(dtcont * safefac)
        } else {
            None
        }
    }

    /// Snapshot of the persistent contact history at the start of an explicit
    /// increment (`xstateini` of `nonlingeo.c`).
    pub fn snapshot_state(&self) -> Vec<ccx_contact::ContactState> {
        self.states.clone()
    }

    /// Restore a snapshot from [`Self::snapshot_state`].
    pub fn restore_state(&mut self, snapshot: Vec<ccx_contact::ContactState>) {
        self.states = snapshot;
    }

    /// Refresh the node-to-surface tributary areas on the current
    /// configuration (`gencontelem_n2f.f` lines 405-420, 813).
    pub fn refresh_node_penalties(&mut self, displacements: &[[f64; 3]]) {
        let mut deformed_coords = self.coords.clone();
        for (coord, u) in deformed_coords.iter_mut().zip(displacements) {
            for i in 0..3 {
                coord[i] += u[i];
            }
        }
        for pair in &mut self.pairs {
            if let RuntimePair::Node(pair) = pair {
                let deformed = mean_area_from_faces(
                    &pair.area_faces,
                    &pair.definition.slave_nodes,
                    &deformed_coords,
                );
                if pair.reference_area > 0.0 && deformed > 0.0 {
                    let scale = deformed / pair.reference_area;
                    pair.options.normal_penalty =
                        (pair.base_normal_penalty * scale).max(f64::MIN_POSITIVE);
                    pair.options.tangential_penalty =
                        (pair.base_tangential_penalty * scale).max(f64::MIN_POSITIVE);
                }
            }
        }
    }

    /// Use the large-sliding (deformed) pairing for the face-based pairs.
    ///
    /// The explicit dynamic driver calls this once: the contact elements are
    /// regenerated from the current nodal state at every time step
    /// (`gencontelem_f2f.f`), so the pairing, normals and areas must follow
    /// `coords + u` instead of the reference configuration.
    pub fn set_deformed_pairing(&mut self, deformed: bool) {
        self.deformed_pairing = deformed;
    }

    /// Freeze the face-based active set for a new increment.
    ///
    /// `gencontelem_f2f.f` regenerates the contact elements once per
    /// increment, so the active set stays fixed during the Newton iterations.
    pub fn begin_increment(&mut self) {
        for state in &mut self.states {
            state.begin_increment();
        }
    }

    /// Evaluate every pair at the current displacements.
    ///
    /// `displacements` holds one vector per model node.  The contact force on
    /// a slave is `p n - t`, the tangent is its derivative with respect to the
    /// nodal displacements.
    pub fn evaluate(&mut self, displacements: &[[f64; 3]]) -> Result<ContactForces, SolveError> {
        if displacements.len() != self.coords.len() {
            return Err(SolveError::Fem(format!(
                "contact evaluation: {} displacement vectors for {} nodes",
                displacements.len(),
                self.coords.len()
            )));
        }
        let mut out = ContactForces::default();
        self.last_blocks.clear();
        self.refresh_node_penalties(displacements);
        for (index, pair) in self.pairs.iter_mut().enumerate() {
            let state = &mut self.states[index];
            let blocks = match pair {
                RuntimePair::Node(pair) => {
                    let old_pairs = state.pairs.clone();
                    let mut blocks = ccx_contact::evaluate(
                        std::slice::from_ref(&pair.definition),
                        &self.coords,
                        displacements,
                        state,
                        &pair.options,
                    )
                    .map_err(|error| SolveError::Fem(format!("contact: {error}")))?;
                    apply_node_surface_law(
                        pair,
                        &mut blocks,
                        state,
                        &old_pairs,
                        displacements,
                        false,
                    );
                    Ok(blocks)
                }
                RuntimePair::Face(pair) => {
                    let evaluate = if self.deformed_pairing {
                        ccx_contact::evaluate_formulation_deformed
                    } else {
                        ccx_contact::evaluate_formulation
                    };
                    evaluate(
                        pair.formulation,
                        std::slice::from_ref(&pair.definition),
                        &self.coords,
                        displacements,
                        state,
                        &pair.options,
                    )
                }
            }
            .map_err(|error| SolveError::Fem(format!("contact: {error}")))?;
            for block in blocks {
                out.max_gap = out.max_gap.max(block.gap);
                out.node_forces.extend(block.node_forces.iter().copied());
                out.tangent.extend(block.row_tangent.iter().copied());
                self.last_blocks.push(block);
            }
        }
        Ok(out)
    }
}

/// `true` when the named `*SURFACE` belongs to axisymmetric (`CAX*`)
/// elements; the contact integration then uses the `2 pi r` wedge weight
/// (`gen3dfrom2d.f`).
fn surface_is_axisymmetric(model: &Model, name: &str) -> bool {
    let Some(surface) = model.surfaces.get(&name.trim().to_ascii_uppercase()) else {
        return false;
    };
    surface.faces.iter().any(|(element, _)| {
        model.elements.get(*element).is_some_and(|element| {
            matches!(
                element.etype,
                ElementType::CAX3
                    | ElementType::CAX4
                    | ElementType::CAX4R
                    | ElementType::CAX6
                    | ElementType::CAX8
                    | ElementType::CAX8R
            )
        })
    })
}

impl ContactRuntime {
    /// Velocity-aware evaluation for explicit dynamics.
    ///
    /// Same contract as [`ContactRuntime::evaluate`], with the nodal
    /// velocities used by the contact damping (`*CONTACT DAMPING`, including
    /// `TANGENT FRACTION`). The face-based pairs use
    /// [`ccx_contact::evaluate_formulation_with_velocities`]; node-to-surface
    /// pairs fall back to the velocity-free form (the per-node state
    /// velocities would be needed and are not set by this call).
    pub fn evaluate_with_velocities(
        &mut self,
        displacements: &[[f64; 3]],
        velocities: &[[f64; 3]],
    ) -> Result<ContactForces, SolveError> {
        if displacements.len() != self.coords.len() || velocities.len() != self.coords.len() {
            return Err(SolveError::Fem(format!(
                "contact evaluation: {} displacement and {} velocity vectors for {} nodes",
                displacements.len(),
                velocities.len(),
                self.coords.len()
            )));
        }
        let mut out = ContactForces::default();
        self.last_blocks.clear();
        for (index, pair) in self.pairs.iter_mut().enumerate() {
            let state = &mut self.states[index];
            let blocks = match pair {
                RuntimePair::Node(pair) => {
                    let old_pairs = state.pairs.clone();
                    let mut blocks = ccx_contact::evaluate(
                        std::slice::from_ref(&pair.definition),
                        &self.coords,
                        displacements,
                        state,
                        &pair.options,
                    )
                    .map_err(|error| SolveError::Fem(format!("contact: {error}")))?;
                    apply_node_surface_law(
                        pair,
                        &mut blocks,
                        state,
                        &old_pairs,
                        displacements,
                        true,
                    );
                    blocks
                }
                RuntimePair::Face(pair) => {
                    if let Some(source) = pair.source_face.as_ref() {
                        let forces = source.forces(&self.coords, displacements, self.coords.len());
                        out.node_forces.extend(forces);
                        Vec::new()
                    } else {
                        ccx_contact::evaluate_formulation_with_velocities(
                            pair.formulation,
                            std::slice::from_ref(&pair.definition),
                            &self.coords,
                            displacements,
                            velocities,
                            state,
                            &pair.options,
                        )
                        .map_err(|error| SolveError::Fem(format!("contact: {error}")))?
                    }
                }
            };
            for block in blocks {
                out.max_gap = out.max_gap.max(block.gap);
                out.node_forces.extend(block.node_forces.iter().copied());
                out.tangent.extend(block.row_tangent.iter().copied());
                self.last_blocks.push(block);
            }
        }
        Ok(out)
    }
}

/// Expand the slave surface faces used for the nodal tributary area
/// (`tiefaccont.f` + `gencontelem_n2f.f` lines 380-420).  The face list is
/// kept on the runtime so the area can be recomputed on a deformed
/// configuration without borrowing the model.
fn slave_area_faces(model: &Model, surface_name: &str, slave: &[usize]) -> Vec<Vec<usize>> {
    let upper = surface_name.trim().to_ascii_uppercase();
    if let Some(surface) = model.surfaces.get(&upper)
        && !surface.faces.is_empty()
    {
        let mut faces = Vec::new();
        for &(element_index, label) in &surface.faces {
            let Some(element) = model.elements.get(element_index) else {
                continue;
            };
            let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, label) else {
                continue;
            };
            let face: Vec<usize> = local
                .iter()
                .filter_map(|&l| element.nodes.get(l).copied())
                .collect();
            if face.len() == local.len() {
                faces.push(face);
            }
        }
        return faces;
    }
    let mut faces = Vec::new();
    for &node in slave {
        for element in &model.elements {
            if !element.nodes.contains(&node) {
                continue;
            }
            for label in 1..=6u8 {
                let Ok(local) =
                    ccx_contact::surface_face_nodes(&element.etype, FaceLabel::S(label))
                else {
                    continue;
                };
                let face: Vec<usize> = local
                    .iter()
                    .filter_map(|&l| element.nodes.get(l).copied())
                    .collect();
                if face.len() == local.len() && face.contains(&node) && !faces.contains(&face) {
                    faces.push(face);
                }
            }
        }
    }
    faces
}

fn face_weight(len: usize, position: usize) -> f64 {
    match len {
        3 => 1.0 / 3.0,
        4 => 1.0 / 4.0,
        6 if position < 3 => 1.0 / 999.0,
        6 => 332.0 / 999.0,
        8 if position < 4 => 1.0 / 100.0,
        8 => 24.0 / 100.0,
        _ => 0.0,
    }
}

fn mean_area_from_faces(faces: &[Vec<usize>], slave: &[usize], coords: &[[f64; 3]]) -> f64 {
    if slave.is_empty() {
        return 1.0;
    }
    let mut node_area = vec![0.0; coords.len()];
    for face in faces {
        let area = face_area_quad(coords, face);
        if !(area.is_finite() && area > 0.0) {
            continue;
        }
        for (k, &node) in face.iter().enumerate() {
            let weight = face_weight(face.len(), k);
            if node < node_area.len() {
                node_area[node] += area * weight;
            }
        }
    }
    let mut total = 0.0;
    let mut count = 0usize;
    for &node in slave {
        if let Some(&area) = node_area.get(node)
            && area > 0.0
        {
            total += area;
            count += 1;
        }
    }
    if count > 0 { total / count as f64 } else { 1.0 }
}

/// Apply the node-to-surface linear pressure-overclosure smoothing and the
/// Coulomb friction law of `springforc_n2f.f` (lines 293-529) on top of the
/// ideal law returned by `ccx-contact`.
///
/// `springforc_n2f.f` uses `0.5 + atan(-clear/eps)/pi` with
/// `eps = tension * pi / K`.  In explicit dynamics (`nmethod == 4`) the
/// normal force is zero for positive clearance (separation); in implicit
/// analyses the smoothed force remains active up to the spring generation
/// distance `c0`.  The friction block runs whenever the spring exists, even
/// when the normal force is tiny: with a large friction coefficient the
/// tangential force remains in the stick branch while the smoothed normal
/// force is only just positive, which is why the contact state must be
/// updated consistently.
fn apply_node_surface_law(
    pair: &NodePair,
    blocks: &mut [ccx_contact::ContactBlock],
    state: &mut ccx_contact::ContactState,
    old_pairs: &[Vec<ccx_contact::SlaveContactState>],
    displacements: &[[f64; 3]],
    explicit: bool,
) {
    let pi = std::f64::consts::PI;
    let mu = pair
        .options
        .friction
        .or(pair.definition.friction)
        .unwrap_or(0.0);
    let kt = pair.options.tangential_penalty;
    for block in blocks {
        // `gencontelem_n2f.f` generates a spring while `clear <= c0`, i.e.
        // `gap >= -max_gap`; outside that range there is no spring and no
        // state update.
        if block.gap < -pair.options.max_gap {
            continue;
        }
        let si = pair
            .definition
            .slave_nodes
            .iter()
            .position(|&node| node == block.slave)
            .unwrap_or(block.slave);
        let old_slip = old_pairs
            .first()
            .and_then(|pairs| pairs.get(si))
            .map(|st| st.slip)
            .unwrap_or(block.slip);
        let mut pressure = block.pressure;
        if let Some(eps) = pair.smoothing_eps
            && eps > 0.0
        {
            if explicit && block.gap < 0.0 {
                pressure = 0.0;
            } else {
                let factor = 0.5 + (block.gap / eps).atan() / pi;
                pressure = pair.options.normal_penalty * block.gap * factor;
            }
        }
        let mut relative = [0.0; 3];
        for &(node, weight) in &block.node_weights {
            if let Some(u) = displacements.get(node) {
                for i in 0..3 {
                    relative[i] += weight * u[i];
                }
            }
        }
        let normal_dot = relative[0] * block.normal[0]
            + relative[1] * block.normal[1]
            + relative[2] * block.normal[2];
        let tangential = [
            relative[0] - normal_dot * block.normal[0],
            relative[1] - normal_dot * block.normal[1],
            relative[2] - normal_dot * block.normal[2],
        ];
        let mut shear = [0.0; 3];
        let mut new_slip = old_slip;
        if mu > 0.0 {
            let trial = [
                kt * (tangential[0] - old_slip[0]),
                kt * (tangential[1] - old_slip[1]),
                kt * (tangential[2] - old_slip[2]),
            ];
            let trial_norm =
                (trial[0] * trial[0] + trial[1] * trial[1] + trial[2] * trial[2]).sqrt();
            let limit = mu * pressure.abs();
            if trial_norm < limit || trial_norm <= 0.0 {
                shear = trial;
            } else {
                let dir = [
                    trial[0] / trial_norm,
                    trial[1] / trial_norm,
                    trial[2] / trial_norm,
                ];
                shear = [limit * dir[0], limit * dir[1], limit * dir[2]];
                new_slip = [
                    tangential[0] - shear[0] / kt,
                    tangential[1] - shear[1] / kt,
                    tangential[2] - shear[2] / kt,
                ];
            }
        }
        let residual = [
            pressure * block.normal[0] - shear[0],
            pressure * block.normal[1] - shear[1],
            pressure * block.normal[2] - shear[2],
        ];
        block.pressure = pressure;
        block.residual = residual;
        block.point_force = residual;
        block.traction = residual;
        block.slip = new_slip;
        let weights = block.node_weights.clone();
        for (node, force) in &mut block.node_forces {
            if let Some((_, weight)) = weights.iter().find(|(n, _)| *n == *node) {
                for i in 0..3 {
                    force[i] = weight * residual[i];
                }
            }
        }
        if let Some(st) = state.pairs.first_mut().and_then(|pairs| pairs.get_mut(si)) {
            st.active = true;
            st.pressure = pressure;
            st.gap = block.gap;
            st.normal = block.normal;
            st.traction = residual;
            st.tangential = tangential;
            st.slip = new_slip;
        }
    }
}

/// Tangent basis on the master face (`printoutcontact.f` lines 148-165,
/// `springforc_n2f.f` lines 395-413).
fn tangent_basis(normal: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut t1 = if 1.0 - normal[0].abs() < 1.5231e-6 {
        [
            -normal[2] * normal[0],
            -normal[2] * normal[1],
            1.0 - normal[2] * normal[2],
        ]
    } else {
        [
            1.0 - normal[0] * normal[0],
            -normal[0] * normal[1],
            -normal[0] * normal[2],
        ]
    };
    let d = (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]).sqrt();
    if d > 0.0 {
        for value in &mut t1 {
            *value /= d;
        }
    }
    let t2 = [
        normal[1] * t1[2] - normal[2] * t1[1],
        normal[2] * t1[0] - normal[0] * t1[2],
        normal[0] * t1[1] - normal[1] * t1[0],
    ];
    (t1, t2)
}

fn young_modulus(model: &Model, element_index: usize) -> Option<f64> {
    let section = model.section_of(element_index)?;
    let material = model
        .materials
        .get(model.sections.get(section)?.material())?;
    material.elastic.as_ref().map(|elastic| elastic.young)
}

/// Master surface of a named `*SURFACE`: node set plus expanded faces.
fn master_surface(model: &Model, name: &str) -> Result<(MasterSurface, Vec<usize>), SolveError> {
    let surface = model
        .surfaces
        .get(&name.trim().to_ascii_uppercase())
        .ok_or_else(|| SolveError::Fem(format!("contact: unknown surface '{name}'")))?;
    let mut nodes = surface.nodes.clone();
    let mut faces = Vec::with_capacity(surface.faces.len());
    let mut elements = Vec::new();
    for &(element_index, label) in &surface.faces {
        let Some(element) = model.elements.get(element_index) else {
            continue;
        };
        let local = ccx_contact::surface_face_nodes(&element.etype, label).map_err(|error| {
            SolveError::Fem(format!(
                "contact: surface '{name}', element {} face {label}: {error}",
                element.id
            ))
        })?;
        let face: Vec<usize> = local
            .iter()
            .filter_map(|&local| element.nodes.get(local).copied())
            .collect();
        if face.len() != local.len() {
            continue;
        }
        nodes.extend_from_slice(&face);
        faces.push((face, label));
        elements.push(element_index);
    }
    if faces.is_empty() {
        return Err(SolveError::Fem(format!(
            "contact: master surface '{name}' has no element faces"
        )));
    }
    nodes.sort_unstable();
    nodes.dedup();
    Ok((
        MasterSurface {
            nodes: nodes.clone(),
            faces,
        },
        elements,
    ))
}

/// Slave surface of a pair: node set for `TYPE=NODE`, full face surface
/// otherwise.
fn slave_surface(model: &Model, name: &str) -> Result<(Vec<usize>, MasterSurface), SolveError> {
    let surface = model
        .surfaces
        .get(&name.trim().to_ascii_uppercase())
        .ok_or_else(|| SolveError::Fem(format!("contact: unknown surface '{name}'")))?;
    if !surface.nodes.is_empty() {
        let mut nodes = surface.nodes.clone();
        nodes.sort_unstable();
        nodes.dedup();
        return Ok((
            nodes.clone(),
            MasterSurface {
                nodes,
                faces: Vec::new(),
            },
        ));
    }
    let (master, _) = master_surface(model, name)?;
    Ok((master.nodes.clone(), master))
}

/// Mean tributary area of the slave nodes (`springarea(1)` of
/// `tiefaccont.f` + `gencontelem_n2f.f` lines 380-420).
///
/// For a facial slave `*SURFACE` only the **listed slave faces** contribute,
/// weighted per node exactly like `xnoels` of `tiefaccont.f`:
///
/// * 3-node face: `1/3` each;
/// * 4-node face: `1/4` each;
/// * 6-node triangle: corners `1/999`, midside nodes `332/999` (the
///   shifted positive weights of `tiefaccont.f` lines 292-301);
/// * 8-node quad: corners `1/100`, midside nodes `24/100` (lines 353-361).
///
/// Summing the three (or six) faces of a solid around a node (the previous
/// implementation) overestimated the tributary area by a factor of three on
/// a single-face slave surface, giving a node-to-surface penalty three times
/// too stiff (it showed up as an ~8 % error in the static normal response of
/// `contact18`). A `TYPE=NODE` surface without element faces has no facial
/// slave list; its area falls back to the adjacent element faces.
///
/// The node-to-face crate contract carries one `normal_penalty` per pair, so
/// the pair uses the mean of the nodal tributary areas.
fn mean_slave_area(model: &Model, surface_name: &str, slave: &[usize], coords: &[[f64; 3]]) -> f64 {
    if slave.is_empty() {
        return 1.0;
    }
    let surface = model
        .surfaces
        .get(&surface_name.trim().to_ascii_uppercase());
    if let Some(surface) = surface
        && !surface.faces.is_empty()
    {
        let mut node_area = vec![0.0; coords.len()];
        for &(element_index, label) in &surface.faces {
            let Some(element) = model.elements.get(element_index) else {
                continue;
            };
            let Ok(local) = ccx_contact::surface_face_nodes(&element.etype, label) else {
                continue;
            };
            let face: Vec<usize> = local
                .iter()
                .filter_map(|&l| element.nodes.get(l).copied())
                .collect();
            if face.len() != local.len() {
                continue;
            }
            let area = face_area_quad(coords, &face);
            if !(area.is_finite() && area > 0.0) {
                continue;
            }
            for (k, &node) in face.iter().enumerate() {
                let weight = match face.len() {
                    3 => 1.0 / 3.0,
                    4 => 1.0 / 4.0,
                    6 if k < 3 => 1.0 / 999.0,
                    6 => 332.0 / 999.0,
                    8 if k < 4 => 1.0 / 100.0,
                    8 => 24.0 / 100.0,
                    _ => 0.0,
                };
                if node < node_area.len() {
                    node_area[node] += area * weight;
                }
            }
        }
        let mut total = 0.0;
        let mut count = 0usize;
        for &node in slave {
            if let Some(&area) = node_area.get(node)
                && area > 0.0
            {
                total += area;
                count += 1;
            }
        }
        if count > 0 {
            return total / count as f64;
        }
    }
    // `TYPE=NODE` slave surface (no face list): use the adjacent element
    // faces of the slave nodes as before.
    let mut total = 0.0;
    let mut count = 0usize;
    for &node in slave {
        let mut area = 0.0;
        for element in &model.elements {
            if !element.nodes.contains(&node) {
                continue;
            }
            for label in 1..=6u8 {
                let Ok(local) =
                    ccx_contact::surface_face_nodes(&element.etype, FaceLabel::S(label))
                else {
                    continue;
                };
                let face: Vec<usize> = local
                    .iter()
                    .filter_map(|&l| element.nodes.get(l).copied())
                    .collect();
                if face.len() != local.len() || !face.contains(&node) {
                    continue;
                }
                let weight = match face.len() {
                    3 => 1.0 / 3.0,
                    4 => 1.0 / 4.0,
                    6 => {
                        let position = face.iter().position(|&n| n == node).unwrap_or(0);
                        if position < 3 {
                            1.0 / 999.0
                        } else {
                            332.0 / 999.0
                        }
                    }
                    8 => {
                        let position = face.iter().position(|&n| n == node).unwrap_or(0);
                        if position < 4 {
                            1.0 / 100.0
                        } else {
                            24.0 / 100.0
                        }
                    }
                    _ => continue,
                };
                let a = face_area_quad(coords, &face);
                if a.is_finite() && a > 0.0 {
                    area += a * weight;
                }
            }
        }
        if area > 0.0 {
            total += area;
            count += 1;
        }
    }
    if count == 0 {
        1.0
    } else {
        total / count as f64
    }
}

/// Area of a face from its corner nodes via the quad/triangle split.
fn face_area_quad(coords: &[[f64; 3]], face: &[usize]) -> f64 {
    let corners: Vec<[f64; 3]> = match face.len() {
        6 => vec![coords[face[0]], coords[face[1]], coords[face[2]]],
        8 => vec![
            coords[face[0]],
            coords[face[1]],
            coords[face[2]],
            coords[face[3]],
        ],
        _ => face.iter().map(|&node| coords[node]).collect(),
    };
    if corners.len() < 3 {
        return 0.0;
    }
    let mut area = 0.0;
    for i in 1..corners.len() - 1 {
        let a = [
            corners[i][0] - corners[0][0],
            corners[i][1] - corners[0][1],
            corners[i][2] - corners[0][2],
        ];
        let b = [
            corners[i + 1][0] - corners[0][0],
            corners[i + 1][1] - corners[0][1],
            corners[i + 1][2] - corners[0][2],
        ];
        let c = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        area += 0.5 * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    }
    area
}

fn surface_node_list(model: &Model, name: &str) -> Vec<usize> {
    let mut nodes = model
        .surfaces
        .get(&name.trim().to_ascii_uppercase())
        .map(|surface| surface.nodes.clone())
        .unwrap_or_default();
    if nodes.is_empty()
        && let Ok((surface, _)) = master_surface(model, name)
    {
        nodes = surface.nodes;
    }
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// Move a list of nodes onto the master surface when their clearance is
/// within `tolerance` (`adjustcontactnodes.f` lines 242-256).
fn shift_nodes_onto_master(
    coords: &mut [[f64; 3]],
    nodes: &[usize],
    master: &MasterSurface,
    tolerance: f64,
) {
    // Use the contact closest-point projection (the same `attach_2d`
    // constrained projection as `adjustcontactnodes.f`) rather than the MPC
    // projection: the adjustment direction must match the contact normal.
    let pair = FaceContactPair {
        slave: MasterSurface {
            nodes: nodes.to_vec(),
            faces: Vec::new(),
        },
        master: master.clone(),
        friction: None,
    };
    let options = FaceContactOptions {
        adjust: Some(tolerance),
        ..Default::default()
    };
    if let Ok(adjusted) = ccx_contact::adjust_initial_gap_and_normals(
        std::slice::from_ref(&pair),
        coords,
        &vec![[0.0; 3]; coords.len()],
        &options,
    ) {
        for (&node, (clear, normal)) in nodes.iter().zip(adjusted) {
            if node >= coords.len() || clear == 0.0 {
                continue;
            }
            for i in 0..3 {
                coords[node][i] -= clear * normal[i];
            }
        }
        return;
    }
    for &node in nodes {
        if node >= coords.len() {
            continue;
        }
        let p = coords[node];
        let mut best: Option<crate::mpc::FaceWeights> = None;
        for (face_nodes, _) in &master.faces {
            let Some(projection) = crate::mpc::project_on_face(face_nodes, coords, p) else {
                continue;
            };
            if best
                .as_ref()
                .is_none_or(|current| projection.distance < current.distance)
            {
                best = Some(projection);
            }
        }
        let Some(projection) = best else {
            continue;
        };
        if projection.clearance > tolerance {
            continue;
        }
        for i in 0..3 {
            coords[node][i] -= projection.clearance * projection.normal[i];
        }
    }
}

/// Apply `*CONTACT PAIR, ADJUST=` to the runtime coordinates.
fn adjust_slaves(
    model: &Model,
    name: &str,
    master: &MasterSurface,
    adjust: Option<f64>,
    adjust_set: Option<&str>,
    coords: &mut [[f64; 3]],
) {
    // `ADJUST=<set>` names a node set; `contactpairs.f` then adjusts every
    // node of that set onto the master regardless of its distance
    // (`adjustcontactnodes.f` has no tolerance check for `iset != 0`).
    let tolerance = match adjust {
        Some(value) => value,
        None if adjust_set.is_some() => f64::INFINITY,
        None => return,
    };
    let mut slave = surface_node_list(model, name);
    if let Some(set) = adjust_set
        && let Some(nodes) = model.node_set(set)
    {
        slave.retain(|node| nodes.contains(node));
    }
    shift_nodes_onto_master(coords, &slave, master, tolerance);
}

/// Apply the standalone `Model::adjust` requests (`*ADJUST`) of a pair.
///
/// The parser records both the numeric `ADJUST=` of `*CONTACT PAIR` and an
/// explicit `*ADJUST` card.  An entry that names the pair's slave surface (or
/// whose resolved nodes belong to it) is shifted onto this pair's master at
/// the start of the job, as `adjustcontactnodes.f` does.  Entries that only
/// list nodes are matched against every pair; the shift is idempotent.
fn adjust_requests(
    model: &Model,
    slave_surface: &str,
    slave_nodes: &[usize],
    master: &MasterSurface,
    coords: &mut [[f64; 3]],
) {
    for request in &model.adjust {
        // `ccx-input` records every `*CONTACT PAIR` in `model.adjust` in its
        // canonical form. A pair *without* `ADJUST=` produces
        // `surface = slave`, `nset = None`, `value = None`; that is not a
        // request and must not move the slave nodes (it would remove the
        // initial overclosure of `contact3`). Only a numeric value or a named
        // set is an actual adjustment.
        if request.value.is_none() && request.nset.is_none() {
            continue;
        }
        let named = request
            .surface
            .as_deref()
            .is_some_and(|surface| surface.eq_ignore_ascii_case(slave_surface));
        let nodes: Vec<usize> = if named {
            surface_node_list(model, slave_surface)
        } else if !request.nodes.is_empty()
            && request.nodes.iter().any(|node| slave_nodes.contains(node))
        {
            request.nodes.clone()
        } else {
            continue;
        };
        let tolerance = match request.value {
            Some(value) if value >= 0.0 => value,
            None => f64::INFINITY,
            Some(_) => continue,
        };
        shift_nodes_onto_master(coords, &nodes, master, tolerance);
    }
}

/// `true` when the explicit dynamic mass must be the **consistent** mass
/// matrix (not lumped / diagonalised).
///
/// `e_c3d.f` line ~2276 lumps the mass matrix for explicit dynamics only when
/// `mortar != -1`; for the massless method (`mortar == -1`, all contact pairs
/// `TYPE=MASSLESS`) the consistent mass is kept and the contact boundary
/// nodes are treated as massless (`massless.c`). The explicit central
/// difference must therefore use the consistent internal mass `M_ii`, not the
/// HRZ diagonal: on `contact15` the diagonal gives a first loaded-face
/// response 12.5 % above the reference and the consistent matrix is the
/// source-consistent option. The dynamic driver can use this predicate to
/// skip its explicit diagonalisation.
pub fn explicit_mass_is_consistent(model: &Model) -> bool {
    !model.contact_pairs.is_empty()
        && model
            .contact_pairs
            .iter()
            .all(|pair| matches!(pair.kind, ContactType::Massless))
}

/// Apply every `*ADJUST` / `*CONTACT PAIR, ADJUST=` of `model` to its
/// **reference node coordinates**.
///
/// `adjustcontactnodes.f` moves `co`, not just the contact pairing: the
/// element stiffness, the output coordinates and the contact projection all
/// use the shifted geometry. The contact runtime used to shift only its own
/// copy (`ContactRuntime::coords`), which left the continuum elements at the
/// unadjusted positions and made `punch1/2` differ by 20-41 % of the block
/// maximum. This helper performs the shift once, before the solve, and is
/// idempotent (the runtime adjustment then computes zero clearance).
pub fn apply_adjust_to_model(model: &mut Model) -> Result<(), SolveError> {
    if model.contact_pairs.is_empty()
        && model
            .adjust
            .iter()
            .all(|request| request.nodes.is_empty() && request.surface.is_none())
    {
        return Ok(());
    }
    let mut coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
    for pair in &model.contact_pairs {
        let (master, _) = master_surface(model, &pair.master_surface)?;
        let (slave_nodes, _) = slave_surface(model, &pair.slave_surface)?;
        adjust_slaves(
            model,
            &pair.slave_surface,
            &master,
            pair.adjust,
            pair.adjust_set.as_deref(),
            &mut coords,
        );
        adjust_requests(
            model,
            &pair.slave_surface,
            &slave_nodes,
            &master,
            &mut coords,
        );
    }
    for (node, coordinate) in model.nodes.iter_mut().zip(coords) {
        node.x = coordinate;
    }
    Ok(())
}

/// Build the contact runtime of a model, or `None` when it has no
/// `*CONTACT PAIR`.
pub fn build_contact(model: &Model) -> Result<Option<ContactRuntime>, SolveError> {
    if model.contact_pairs.is_empty() {
        return Ok(None);
    }
    let mut coords: Vec<[f64; 3]> = model.nodes.iter().map(|node| node.x).collect();
    let mut pairs = Vec::new();
    let mut states = Vec::new();

    for pair in &model.contact_pairs {
        if pair
            .slave_surface
            .eq_ignore_ascii_case(&pair.master_surface)
        {
            return Err(SolveError::Fem(
                "contact: self contact of a single surface is not supported by the solver \
                 (ccx_contact::self_contact_pairs is available for a future driver)"
                    .to_string(),
            ));
        }
        let (master, master_elements) = master_surface(model, &pair.master_surface)?;
        let interaction = model.interaction(&pair.interaction);
        let friction = interaction.and_then(|value| value.friction);
        let contact_damping = interaction.and_then(|value| value.contact_damping);
        let conductance = interaction
            .and_then(|value| value.gap_conductance.as_ref())
            .and_then(|table| table.table.first().map(|entry| entry.0));

        let young = master_elements
            .iter()
            .find_map(|&element| young_modulus(model, element))
            .unwrap_or(1.0);
        let (slave_nodes, slave_surface) = slave_surface(model, &pair.slave_surface)?;
        let area = mean_slave_area(model, &pair.slave_surface, &slave_nodes, &coords);
        let law = contact_law(model, &pair.interaction, young, area);
        if law.tied && slave_surface.faces.is_empty() {
            return Err(SolveError::Fem(format!(
                "contact: PRESSURE-OVERCLOSURE=TIED on pair '{}'/'{}' needs a facial \
                 slave surface; a TYPE=NODE slave cannot be tied by ccx-contact",
                pair.slave_surface, pair.master_surface
            )));
        }
        let axisymmetric = surface_is_axisymmetric(model, &pair.slave_surface)
            || surface_is_axisymmetric(model, &pair.master_surface);
        // `gencontelem_n2f.f` builds node-to-surface contact elements for
        // `TYPE=MASSLESS` (`mortar == -1`), even when the slave *SURFACE is
        // given by element faces: one spring per slave node, with the master
        // shape weights in `W_b`.  Keeping Massless on the node path makes
        // the massless operator match that formulation.
        let face_based = matches!(
            pair.kind,
            ContactType::SurfaceToSurface | ContactType::Mortar
        ) || law.tied;

        if face_based {
            let options = FaceContactOptions {
                normal_penalty: law.k,
                tangential_penalty: friction
                    .map(|f| f.stick_slope.unwrap_or(0.5 * young))
                    .unwrap_or(law.k),
                friction: friction.map(|f| f.coefficient),
                damping: contact_damping.map(|value| value.normal),
                tangent_fraction: contact_damping.map(|value| value.tangent_fraction),
                thermal_conductance: conductance,
                adjust: pair.adjust,
                axisymmetric,
                exponential: law.exponential,
            };
            adjust_slaves(
                model,
                &pair.slave_surface,
                &master,
                pair.adjust,
                pair.adjust_set.as_deref(),
                &mut coords,
            );
            adjust_requests(
                model,
                &pair.slave_surface,
                &slave_nodes,
                &master,
                &mut coords,
            );
            let definition = FaceContactPair {
                slave: slave_surface,
                master,
                friction: friction.map(|f| f.coefficient),
            };
            let formulation = if law.tied {
                ContactFormulation::Tied
            } else if pair.kind == ContactType::Mortar {
                ContactFormulation::Mortar
            } else if pair.kind == ContactType::Massless {
                ContactFormulation::Massless
            } else {
                ContactFormulation::SurfaceToSurface
            };
            states.push(ContactState::new_for_face_pairs(std::slice::from_ref(
                &definition,
            )));
            pairs.push(RuntimePair::Face(FacePair {
                definition,
                options,
                formulation,
                source_face: None,
                source_scaling: Vec::new(),
                source_previous_count: 0,
                source_scaling_active: false,
                slave_name: pair.slave_surface.clone(),
                master_name: pair.master_surface.clone(),
            }));
        } else {
            let area_faces = slave_area_faces(model, &pair.slave_surface, &slave_nodes);
            let normal_penalty = law.k * area;
            // `springforc_n2f.f`: the stick slope `elcon(7)` is multiplied by
            // the representative spring area, `xk = stickslope*springarea(1)`.
            // Without an explicit `*FRICTION` slope the normal penalty is
            // used (the previous behaviour).
            let tangential_penalty = friction
                .map(|f| f.stick_slope.unwrap_or(0.5 * young) * area)
                .unwrap_or(normal_penalty);
            let options = ContactOptions {
                normal_penalty: normal_penalty.max(f64::MIN_POSITIVE),
                tangential_penalty: tangential_penalty.max(f64::MIN_POSITIVE),
                friction: friction.map(|f| f.coefficient),
                max_gap: law.max_gap,
                smoothing: law.smoothing,
                exponential: law.exponential,
            };
            let base_normal_penalty = options.normal_penalty;
            let base_tangential_penalty = options.tangential_penalty;
            let reference_area = area;
            adjust_slaves(
                model,
                &pair.slave_surface,
                &master,
                pair.adjust,
                pair.adjust_set.as_deref(),
                &mut coords,
            );
            adjust_requests(
                model,
                &pair.slave_surface,
                &slave_nodes,
                &master,
                &mut coords,
            );
            let definition = ContactPairDefinition {
                slave_nodes,
                master,
                friction: friction.map(|f| f.coefficient),
            };
            let smoothing_eps = model
                .interaction(&pair.interaction)
                .and_then(|interaction| {
                    let behavior = interaction.surface_behavior.as_ref()?;
                    if !matches!(
                        behavior.pressure_overclosure,
                        ccx_model::PressureOverclosure::Linear
                    ) {
                        return None;
                    }
                    let tension = behavior.tension.filter(|value| *value > 0.0)?;
                    let k = law.k;
                    if k > 0.0 {
                        Some(tension * std::f64::consts::PI / k)
                    } else {
                        None
                    }
                });
            states.push(ContactState::new(std::slice::from_ref(&definition)));
            pairs.push(RuntimePair::Node(NodePair {
                definition,
                options,
                base_normal_penalty,
                base_tangential_penalty,
                reference_area,
                area_faces,
                smoothing_eps,
                slave_name: pair.slave_surface.clone(),
                master_name: pair.master_surface.clone(),
            }));
        }
    }

    let pair_names = pairs
        .iter()
        .map(|pair| match pair {
            RuntimePair::Node(pair) => (pair.slave_name.clone(), pair.master_name.clone()),
            RuntimePair::Face(pair) => (pair.slave_name.clone(), pair.master_name.clone()),
        })
        .collect();
    // A pure explicit-dynamic job re-pairs the contact surfaces on the
    // deformed configuration at every time step (`gencontelem_f2f.f`); the
    // static driver keeps the small-sliding reference pairing. Mixed jobs keep
    // the reference pairing for now (the driver can override it with
    // `set_deformed_pairing`).
    let deformed_pairing = !model.steps.is_empty()
        && model.steps.iter().all(|step| {
            step.procedure == Procedure::Dynamic
                && step
                    .dynamic
                    .as_ref()
                    .is_some_and(|options| options.explicit)
        });
    Ok(Some(ContactRuntime {
        pairs,
        states,
        coords,
        last_blocks: Vec::new(),
        pair_names,
        deformed_pairing,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Elastic, ElasticType, Element, ElementType, Material, Section};

    fn two_cubes() -> Model {
        // The upper cube overlaps the lower one by 0.1 (its bottom face is at
        // z = 0.9), which is the situation `*ADJUST` and the contact law see.
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 0.9],
            [1.0, 0.0, 0.9],
            [1.0, 1.0, 0.9],
            [0.0, 1.0, 0.9],
            [0.0, 0.0, 1.9],
            [1.0, 0.0, 1.9],
            [1.0, 1.0, 1.9],
            [0.0, 1.0, 1.9],
        ];
        let mut model = Model::new();
        for (i, c) in coords.iter().enumerate() {
            model.add_node((i + 1) as i32, *c).unwrap();
        }
        model.elements.push(Element {
            id: 1,
            etype: ElementType::C3D8,
            nodes: vec![0, 1, 2, 3, 4, 5, 6, 7],
            elset: None,
        });
        model.elements.push(Element {
            id: 2,
            etype: ElementType::C3D8,
            nodes: vec![8, 9, 10, 11, 12, 13, 14, 15],
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.element_map.insert(2, 1);
        model.materials.push(Material {
            name: "M".to_string(),
            elastic: Some(Elastic {
                kind: ElasticType::Isotropic,
                young: 1000.0,
                poisson: 0.0,
                table: Vec::new(),
            }),
            ..Material::default()
        });
        model.sections.push(Section::Solid {
            elements: vec![0, 1],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model.surfaces.insert(
            "SMAST".to_string(),
            ccx_model::Surface {
                name: "SMAST".to_string(),
                faces: vec![(0, FaceLabel::S(2))],
                nodes: Vec::new(),
            },
        );
        model.surfaces.insert(
            "SSLAV".to_string(),
            ccx_model::Surface {
                name: "SSLAV".to_string(),
                faces: vec![(1, FaceLabel::S(1))],
                nodes: Vec::new(),
            },
        );
        model.surfaces.insert(
            "SNODE".to_string(),
            ccx_model::Surface {
                name: "SNODE".to_string(),
                faces: Vec::new(),
                nodes: vec![8, 9, 10, 11],
            },
        );
        model
    }

    #[test]
    fn face_to_face_contact_pushes_the_slaves_apart() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let mut runtime = build_contact(&model).unwrap().expect("contact");
        assert_eq!(runtime.len(), 1);
        // The upper cube already penetrates the master face by 0.1.
        let u = vec![[0.0; 3]; model.nodes.len()];
        let forces = runtime.evaluate(&u).unwrap();
        assert!(!forces.node_forces.is_empty());
        // `node_forces` contains the action-reaction pairs; the slave nodes
        // (8..12) carry the upward contact force.
        let upward: f64 = forces
            .node_forces
            .iter()
            .filter(|(node, _)| (8..12).contains(node))
            .map(|(_, force)| force[2])
            .sum();
        assert!(upward > 0.0, "contact must push the slave up: {upward}");
        assert!(forces.max_gap > 0.09);
        // The default stiffness is 50 * E = 50000 (pressure/length).
        let expected = 50.0 * 1000.0 * 0.1;
        assert!((upward - expected).abs() / expected < 1e-9);
    }

    #[test]
    fn contact_output_is_retained_after_evaluation() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let mut runtime = build_contact(&model).unwrap().expect("contact");
        assert_eq!(
            runtime.pair_names(),
            [("SSLAV".to_string(), "SMAST".to_string())]
        );
        let u = vec![[0.0; 3]; model.nodes.len()];
        runtime.evaluate(&u).unwrap();
        let output = runtime.output();
        assert_eq!(output.pairs.len(), 1);
        assert!(output.pairs[0].area > 0.0);
        assert!(!output.pairs[0].nodes.is_empty());
    }

    #[test]
    fn facial_node_to_surface_uses_only_the_listed_slave_faces() {
        let model = two_cubes();
        // A real face slave (`*SURFACE` on element faces) has four nodes on
        // one unit face: each node's `springarea(1)` is 1/4, not the sum of
        // the three element faces around the node (3/4).
        assert!(
            (mean_slave_area(&model, "SSLAV", &[8, 9, 10, 11], &model_coords(&model)) - 0.25).abs()
                < 1e-14
        );
        assert!(
            (mean_slave_area(&model, "SNODE", &[8, 9, 10, 11], &model_coords(&model)) - 0.75).abs()
                < 1e-14
        );
    }

    fn model_coords(model: &Model) -> Vec<[f64; 3]> {
        model.nodes.iter().map(|node| node.x).collect()
    }

    #[test]
    fn node_to_surface_uses_the_nodal_spring_area() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SNODE".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::NodeToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let mut runtime = build_contact(&model).unwrap().expect("contact");
        let u = vec![[0.0; 3]; model.nodes.len()];
        let forces = runtime.evaluate(&u).unwrap();
        // One block per slave node; each block carries the slave node plus
        // the four master nodes.
        assert_eq!(forces.node_forces.len(), 20);
        // Every slave node carries 0.25 of the face area.
        let upward: f64 = forces
            .node_forces
            .iter()
            .filter(|(node, _)| (8..12).contains(node))
            .map(|(_, force)| force[2])
            .sum();
        assert!(upward > 0.0);
    }

    #[test]
    fn adjust_moves_overlapping_slaves_onto_the_master() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: Some(f64::INFINITY),
            adjust_set: None,
            linear: false,
        });
        let runtime = build_contact(&model).unwrap().expect("contact");
        for node in 8..12 {
            // `*ADJUST` puts the node exactly on the master surface; the
            // contact crate generates the zero-force/full-stiffness spring
            // for `clear == 0` (`gencontelem_f2f.f`), so no seeding is needed.
            assert!((runtime.coords()[node][2] - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn surface_behavior_stiffness_overrides_the_default() {
        let mut model = two_cubes();
        model.interactions.push(ccx_model::SurfaceInteraction {
            name: "INT".to_string(),
            surface_behavior: Some(ccx_model::SurfaceBehavior {
                pressure_overclosure: ccx_model::PressureOverclosure::Linear,
                k: Some(1000.0),
                ..Default::default()
            }),
            ..Default::default()
        });
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: "INT".to_string(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let mut runtime = build_contact(&model).unwrap().expect("contact");
        let u = vec![[0.0; 3]; model.nodes.len()];
        let forces = runtime.evaluate(&u).unwrap();
        let upward: f64 = forces
            .node_forces
            .iter()
            .filter(|(node, _)| (8..12).contains(node))
            .map(|(_, force)| force[2])
            .sum();
        // Face-to-face normal penalty is K itself; the overlapping area is 1
        // and the gap 0.1, so the total force is K * gap * area = 100.
        assert!((upward - 100.0).abs() < 1e-8, "upward={upward}");
    }

    #[test]
    fn tied_surface_behavior_selects_the_tied_formulation() {
        let mut model = two_cubes();
        model.interactions.push(ccx_model::SurfaceInteraction {
            name: "INT".to_string(),
            surface_behavior: Some(ccx_model::SurfaceBehavior {
                pressure_overclosure: ccx_model::PressureOverclosure::Tied,
                k: Some(5000.0),
                ..Default::default()
            }),
            ..Default::default()
        });
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: "INT".to_string(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let runtime = build_contact(&model).unwrap().expect("contact");
        assert!(matches!(
            runtime.pairs.first(),
            Some(RuntimePair::Face(pair)) if pair.formulation == ContactFormulation::Tied
        ));
    }

    #[test]
    fn adjust_request_moves_the_nodes_onto_the_master() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::SurfaceToSurface,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        model.adjust.push(ccx_model::Adjust {
            surface: Some("SSLAV".to_string()),
            value: Some(f64::INFINITY),
            nodes: Vec::new(),
            ..Default::default()
        });
        let runtime = build_contact(&model).unwrap().expect("contact");
        for node in 8..12 {
            assert!((runtime.coords()[node][2] - 1.0).abs() < 1e-5);
        }
    }

    #[test]
    fn massless_models_keep_the_consistent_explicit_mass() {
        let mut model = two_cubes();
        assert!(!super::explicit_mass_is_consistent(&model));
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::Massless,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        assert!(super::explicit_mass_is_consistent(&model));
    }

    #[test]
    fn massless_contact_uses_node_to_surface_blocks() {
        let mut model = two_cubes();
        model.contact_pairs.push(ccx_model::ContactPair {
            slave_surface: "SSLAV".to_string(),
            master_surface: "SMAST".to_string(),
            interaction: String::new(),
            kind: ContactType::Massless,
            small_sliding: false,
            adjust: None,
            adjust_set: None,
            linear: false,
        });
        let runtime = build_contact(&model).unwrap().expect("contact");
        assert!(matches!(runtime.pairs.first(), Some(RuntimePair::Node(_))));
    }
}
