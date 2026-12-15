//! Contact output: the `.dat` `*CONTACT PRINT` statistics
//! (`../src/printoutcontact.f`) and the `.frd` `CONTACT` block
//! (`../src/frd.c` lines 1657-1706).
//!
//! Both writers work on a small neutral description of the solved contact
//! state.  `ccx-contact` now exposes exactly this data:
//! `ccx_contact::ContactOutput` / `ccx_contact::PairContactOutput` carry
//! the integrated `force`, `moment`, `area`, `center_of_gravity`,
//! `mean_normal`, `normal_force` and `shear_force` of `printoutcontact.f`, and
//! `ccx_contact::NodeContactOutput` carries the six `CONTACT` FRD values
//! (`open`, `slip`, `pressure`, `shear`).  The solver still does not copy them
//! into [`ccx_model::StepResult`], so the data hook is explicit:
//!
//! * [`ContactPoint`] — one slave integration point of the `*CONTACT PRINT`
//!   statistics: deformed position, master normal, representative area
//!   (`springarea(1,igauss)`), and the three local stress components
//!   `stx(4:6,1,i)` of `printoutcontact.f`; alternatively fill
//!   [`ContactForces`] directly from a `PairContactOutput`;
//! * [`ContactFrdNode`] — the six values `COPEN`, `CSLIP1`, `CSLIP2`,
//!   `CPRESS`, `CSHEAR1`, `CSHEAR2` of `frd.c` at one slave node, i.e. one
//!   `NodeContactOutput`.
//!
//! `ccx-solver::contact::ContactRuntime` can produce the `ccx-contact` output
//! from its `ContactState`; copying it into the result set (or passing it to
//! [`crate::write_dat_with_contact`] / [`crate::write_frd_with_outputs`]) is
//! the remaining integration step (reported in the final report).  Nothing
//! here guesses a value: a block is only written when the caller supplies the
//! data.
//!
//! # `.dat` format
//!
//! Reproduced literally from `printoutcontact.f`:
//!
//! ```text
//!  statistics for slave set SSLAV, master set SMAST and time  0.1000000E+01
//!
//!    total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)
//!
//!     3.026943E-01  ...
//! ```
//!
//! The labels `CF`, `CFN` and `CFS` select the total, normal-only and
//! shear-only force (`printoutcontact.f` lines 181-196 and 228-234).  The
//! moment, centre of gravity, mean normal, area and normal/shear force
//! follow the same file.
//!
//! # `.frd` format
//!
//! `frd.c` writes one ` -4  CONTACT     6    1` block followed by the six
//! ` -5` component lines and one `%3s%10d%12.5E...` record per slave node.
//! Every value is cast to `float` before printing (`(float)stx[...]`), which
//! [`crate::frd::frd_value_float`] reproduces.

use std::io::{self, Write};

use crate::dat::{format_e12, format_time};
use crate::frd::{cl_line, frd_value_float, pstep_line};

/// Which total force `*CONTACT PRINT` requested (`CF`, `CFN` or `CFS`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ContactPrintKind {
    /// `CF`: normal and shear contribution.
    #[default]
    All,
    /// `CFN`: normal contribution only.
    Normal,
    /// `CFS`: shear contribution only.
    Shear,
}

impl ContactPrintKind {
    /// Parse a `*CONTACT PRINT` data label.  Anything but the three force
    /// labels (`CDIS`, `CELS`, `CSTRESS`, ...) produces `None`, because
    /// `printoutcontact.f` only reacts to `CF`/`CFN`/`CFS`.
    pub fn parse(label: &str) -> Option<Self> {
        match label.trim().to_ascii_uppercase().as_str() {
            "CF" => Some(Self::All),
            "CFN" => Some(Self::Normal),
            "CFS" => Some(Self::Shear),
            _ => None,
        }
    }

    /// The `printoutcontact.f` header line (formats 126/131/132).
    pub fn header(self) -> &'static str {
        match self {
            Self::All => "   total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)",
            Self::Normal => {
                "   total normal surface force (fx,fy,fz) and its moment about the origin (mx,my,mz)"
            }
            Self::Shear => {
                "   total shear surface force (fx,fy,fz) and its moment about the origin (mx,my,mz)"
            }
        }
    }
}

/// One slave integration point of a `*CONTACT PRINT` request.
///
/// The fields mirror `printoutcontact.f`:
///
/// * `coordinates` — `coords(3)` of the slave location (deformed position);
/// * `normal` — `pmastsurf(4:6,igauss)`, the master outward normal **before**
///   the sign flip of lines 169-173;
/// * `area` — `springarea(1,igauss)`;
/// * `normal_stress`/`shear_stress_1`/`shear_stress_2` — `stx(4:6,1,i)` in the
///   local master frame (`t1`, `t2`, `xn` of `printoutcontact.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactPoint {
    pub coordinates: [f64; 3],
    pub normal: [f64; 3],
    pub area: f64,
    pub normal_stress: f64,
    pub shear_stress_1: f64,
    pub shear_stress_2: f64,
}

/// Integrated `*CONTACT PRINT` statistics of one contact pair.
///
/// Either build it with [`ContactForces::integrate`] from the solved contact
/// points, or fill the fields directly when the solver already integrated
/// them.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactForces {
    /// `SLAVE=` surface name, printed upper case (`tieset(2,itie)`).
    pub slave_set: String,
    /// `MASTER=` surface name (`tieset(3,itie)`).
    pub master_set: String,
    /// Total time `ttime + time` (`printoutcontact.f` line 221).
    pub time: f64,
    /// Requested force flavour.
    pub kind: ContactPrintKind,
    /// Total force `f(1:3)`.
    pub force: [f64; 3],
    /// Moment about the origin `xm(1:3)`.
    pub moment: [f64; 3],
    /// Total area.
    pub area: f64,
    /// Centre of gravity `cg(1:3)`.
    pub center: [f64; 3],
    /// Mean normal `xntot(1:3)` (unit).
    pub normal: [f64; 3],
}

impl ContactForces {
    /// Integrate the slave points exactly like `printoutcontact.f`.
    pub fn integrate(
        points: &[ContactPoint],
        kind: ContactPrintKind,
        slave_set: impl Into<String>,
        master_set: impl Into<String>,
        time: f64,
    ) -> Self {
        let mut force = [0.0f64; 3];
        let mut moment = [0.0f64; 3];
        let mut centre = [0.0f64; 3];
        let mut normal = [0.0f64; 3];
        let mut area = 0.0f64;

        for point in points {
            let (xn, t1, t2) = local_frame(point.normal);
            let mut df = [0.0f64; 3];
            match kind {
                ContactPrintKind::Normal => {
                    for i in 0..3 {
                        df[i] = -point.normal_stress * xn[i] * point.area;
                    }
                }
                ContactPrintKind::Shear => {
                    for i in 0..3 {
                        df[i] = (point.shear_stress_1 * t1[i] + point.shear_stress_2 * t2[i])
                            * point.area;
                    }
                }
                ContactPrintKind::All => {
                    for i in 0..3 {
                        df[i] = (-point.normal_stress * xn[i]
                            + point.shear_stress_1 * t1[i]
                            + point.shear_stress_2 * t2[i])
                            * point.area;
                    }
                }
            }
            for i in 0..3 {
                force[i] += df[i];
            }
            moment[0] += point.coordinates[1] * df[2] - point.coordinates[2] * df[1];
            moment[1] += point.coordinates[2] * df[0] - point.coordinates[0] * df[2];
            moment[2] += point.coordinates[0] * df[1] - point.coordinates[1] * df[0];
            area += point.area;
            for i in 0..3 {
                centre[i] += point.coordinates[i] * point.area;
                normal[i] += xn[i] * point.area;
            }
        }

        // `printoutcontact.f` divides unconditionally; guard the empty/zero
        // area case instead of producing NaNs (documented deviation).
        if area != 0.0 {
            for i in 0..3 {
                centre[i] /= area;
                normal[i] /= area;
            }
        }

        Self {
            slave_set: slave_set.into(),
            master_set: master_set.into(),
            time,
            kind,
            force,
            moment,
            area,
            center: centre,
            normal,
        }
    }

    /// Write one `*CONTACT PRINT` block (`printoutcontact.f` lines 218-280).
    pub fn write<W: Write>(&self, out: &mut W) -> io::Result<()> {
        write!(
            out,
            "\n\n\n statistics for slave set {}, master set {} and time {}\n",
            self.slave_set.to_ascii_uppercase(),
            self.master_set.to_ascii_uppercase(),
            format_time(self.time)
        )?;
        writeln!(out)?;
        writeln!(out, "{}", self.kind.header())?;
        writeln!(out)?;
        write_vector(
            out,
            &[
                self.force[0],
                self.force[1],
                self.force[2],
                self.moment[0],
                self.moment[1],
                self.moment[2],
            ],
        )?;

        writeln!(out)?;
        writeln!(out, "   center of gravity and mean normal")?;
        writeln!(out)?;
        write_vector(
            out,
            &[
                self.center[0],
                self.center[1],
                self.center[2],
                self.normal[0],
                self.normal[1],
                self.normal[2],
            ],
        )?;

        let normal_force = self.force[0] * self.normal[0]
            + self.force[1] * self.normal[1]
            + self.force[2] * self.normal[2];
        let shear = [
            self.force[0] - normal_force * self.normal[0],
            self.force[1] - normal_force * self.normal[1],
            self.force[2] - normal_force * self.normal[2],
        ];
        let shear_force = (shear[0] * shear[0] + shear[1] * shear[1] + shear[2] * shear[2]).sqrt();
        let moment_cg = [
            self.moment[0] - self.center[1] * self.force[2] + self.center[2] * self.force[1],
            self.moment[1] - self.center[2] * self.force[0] + self.center[0] * self.force[2],
            self.moment[2] - self.center[0] * self.force[1] + self.center[1] * self.force[0],
        ];

        writeln!(out)?;
        writeln!(out, "   moment about the center of gravity(mx,my,mz)")?;
        writeln!(out)?;
        write_vector(out, &moment_cg)?;

        writeln!(out)?;
        writeln!(
            out,
            "   area,  normal force (+ = tension) and shear force (size)"
        )?;
        writeln!(out)?;
        write_vector(out, &[self.area, normal_force, shear_force])?;
        Ok(())
    }
}

/// Local master frame of `printoutcontact.f` lines 152-173.
///
/// Returns the *flipped* `(xn, t1, t2)` used by the force formulas.
fn local_frame(normal: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let mut xn = normal;
    let norm = (xn[0] * xn[0] + xn[1] * xn[1] + xn[2] * xn[2]).sqrt();
    if norm > 0.0 {
        for value in &mut xn {
            *value /= norm;
        }
    }
    let mut t1 = if 1.0 - xn[0].abs() < 1.5231e-6 {
        [-xn[2] * xn[0], -xn[2] * xn[1], 1.0 - xn[2] * xn[2]]
    } else {
        [1.0 - xn[0] * xn[0], -xn[0] * xn[1], -xn[0] * xn[2]]
    };
    let dt1 = (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]).sqrt();
    if dt1 > 0.0 {
        for value in &mut t1 {
            *value /= dt1;
        }
    }
    let t2 = [
        xn[1] * t1[2] - xn[2] * t1[1],
        xn[2] * t1[0] - xn[0] * t1[2],
        xn[0] * t1[1] - xn[1] * t1[0],
    ];
    (
        [-xn[0], -xn[1], -xn[2]],
        [-t1[0], -t1[1], -t1[2]],
        [-t2[0], -t2[1], -t2[2]],
    )
}

/// `write(5,'(2x,1p,6(1x,e13.6))') (values)` without trailing blanks.
fn write_vector<W: Write>(out: &mut W, values: &[f64]) -> io::Result<()> {
    write!(out, "  ")?;
    for value in values {
        write!(out, " {}", format_e12(*value))?;
    }
    writeln!(out)
}

/// One `*CONTACT PRINT` request of a deck (`../src/contactprints.f`).
///
/// The parser does not store `*CONTACT PRINT` yet (only `*NODE PRINT`,
/// `*EL PRINT` and `*SECTION PRINT`), so [`contact_print_requests_from_deck`]
/// scans the deck like the existing `*SECTION PRINT` reader.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContactPrintRequest {
    /// 0-based step index.
    pub step: usize,
    /// `SLAVE=` surface name as written (compared case-insensitively).
    pub slave: String,
    /// `MASTER=` surface name as written.
    pub master: String,
    /// `CF`, `CFN` or `CFS`.
    pub kind: ContactPrintKind,
    /// `FREQUENCY=` (`0` suppresses the request).
    pub frequency: usize,
    /// `TOTALS=` / `TOTALS=YES/ONLY` (`prlab(5)`); informational for now.
    pub totals: bool,
}

/// Scan the `*CONTACT PRINT` cards of an input deck.
///
/// Only the force labels (`CF`, `CFN`, `CFS`) are returned: `printoutcontact.f`
/// ignores `CDIS`/`CELS`/`CSTRESS` (those are written by `printout.f` /
/// `printoutint.f` and need element-wise contact data that the results do not
/// carry yet).  A block without a force label produces no request.
pub fn contact_print_requests_from_deck(
    path: &std::path::Path,
) -> io::Result<Vec<ContactPrintRequest>> {
    use std::io::BufRead;

    struct Pending {
        step: usize,
        slave: String,
        master: String,
        frequency: usize,
        totals: bool,
        kinds: Vec<ContactPrintKind>,
    }

    fn finish(pending: &mut Option<Pending>, requests: &mut Vec<ContactPrintRequest>) {
        let Some(pending) = pending.take() else {
            return;
        };
        for kind in pending.kinds {
            let duplicate = requests.iter().any(|existing| {
                existing.step == pending.step
                    && existing.kind == kind
                    && existing.slave.eq_ignore_ascii_case(&pending.slave)
                    && existing.master.eq_ignore_ascii_case(&pending.master)
            });
            if !duplicate {
                requests.push(ContactPrintRequest {
                    step: pending.step,
                    slave: pending.slave.clone(),
                    master: pending.master.clone(),
                    kind,
                    frequency: pending.frequency,
                    totals: pending.totals,
                });
            }
        }
    }

    let file = std::fs::File::open(path)?;
    let reader = io::BufReader::new(file);
    let mut requests = Vec::new();
    let mut steps = 0usize;
    let mut pending: Option<Pending> = None;

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('*') {
            finish(&mut pending, &mut requests);
            let mut fields = rest.split(',');
            let keyword = fields.next().unwrap_or("").trim().to_ascii_uppercase();
            match keyword.as_str() {
                "STEP" => steps += 1,
                "CONTACT PRINT" => {
                    let mut slave = String::new();
                    let mut master = String::new();
                    let mut frequency = 1usize;
                    let mut totals = false;
                    for field in fields {
                        let Some((name, value)) = field.split_once('=') else {
                            continue;
                        };
                        match name.trim().to_ascii_uppercase().as_str() {
                            "SLAVE" => slave = value.trim().to_string(),
                            "MASTER" => master = value.trim().to_string(),
                            "FREQUENCY" | "FREQUENCYF" => {
                                frequency = value.trim().parse().unwrap_or(1);
                            }
                            "TOTALS" => {
                                totals = !value.trim().eq_ignore_ascii_case("NO");
                            }
                            _ => {}
                        }
                    }
                    pending = Some(Pending {
                        step: steps.saturating_sub(1),
                        slave,
                        master,
                        frequency,
                        totals,
                        kinds: Vec::new(),
                    });
                }
                _ => {}
            }
            continue;
        }
        let Some(pending) = pending.as_mut() else {
            continue;
        };
        for label in trimmed.split([',', ' ', '\t']) {
            if let Some(kind) = ContactPrintKind::parse(label) {
                pending.kinds.push(kind);
            }
        }
    }
    finish(&mut pending, &mut requests);
    Ok(requests)
}

/// Effective `*CONTACT FILE` output selection of one step.
///
/// CalculiX stores the contact request in the persistent `filab(26)` slot:
/// a step without a `*CONTACT FILE` card keeps the previous step's request
/// (`noelfiles.f` only clears it when the current step has such a card).
/// This is the request side of the dynamic `contact18` output.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContactFrdRequest {
    /// 0-based step index.
    pub step: usize,
    /// `CSTR`/`CDIS`/... labels of the request (empty means the default).
    pub keys: Vec<String>,
    /// `NSET=` selection of the card (`None` = all slave nodes).
    pub node_set: Option<Vec<usize>>,
}

/// Resolve the effective `*CONTACT FILE` request of every step, including the
/// inheritance across steps.
///
/// The writer uses the same rule internally; exposing it lets the CLI decide
/// which increments need a [`ContactFrdBlock`] without duplicating
/// `noelfiles.f` semantics.
pub fn contact_file_requests(model: &ccx_model::Model) -> Vec<ContactFrdRequest> {
    let mut active: Option<ContactFrdRequest> = None;
    let mut out = Vec::new();
    for (step, data) in model.steps.iter().enumerate() {
        if !data.contact_file.is_empty() {
            // First contact card of the step clears the inherited request.
            let mut keys = Vec::new();
            let mut node_set = None;
            let mut default = false;
            for request in &data.contact_file {
                if node_set.is_none() {
                    node_set = request.node_set.clone();
                }
                if request.keys.is_empty() {
                    default = true;
                }
                for key in &request.keys {
                    let key = key.trim().to_ascii_uppercase();
                    if (key.starts_with("CSTR") || key.starts_with("CDIS")) && !keys.contains(&key)
                    {
                        keys.push(key);
                    }
                }
            }
            active = (default || !keys.is_empty()).then_some(ContactFrdRequest {
                step,
                keys,
                node_set,
            });
        }
        if let Some(request) = &active {
            out.push(ContactFrdRequest {
                step,
                keys: request.keys.clone(),
                node_set: request.node_set.clone(),
            });
        }
    }
    out
}

/// One slave-node record of the `.frd` `CONTACT` block.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactFrdNode {
    /// 0-based model node index of the slave node.
    pub node: usize,
    /// `COPEN`, `CSLIP1`, `CSLIP2`, `CPRESS`, `CSHEAR1`, `CSHEAR2`
    /// (`stx[6*mi[0]*i + 0..5]` of `frd.c`).
    pub values: [f64; 6],
}

/// The `.frd` `CONTACT` block of one increment.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactFrdBlock {
    /// 0-based step index.
    pub step: usize,
    /// 1-based increment number.
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// Slave nodes, in the order written by `frd.c`.
    pub nodes: Vec<ContactFrdNode>,
}

impl ContactFrdBlock {
    /// Write the block (`frd.c` lines 1669-1705), advancing `loadcase`.
    ///
    /// `model` supplies the node ids; the values are written for the
    /// `CONT` result with the six ` -5` component lines of the reference.
    pub fn write<W: Write>(
        &self,
        out: &mut W,
        model: &ccx_model::Model,
        loadcase: &mut usize,
    ) -> io::Result<()> {
        writeln!(
            out,
            "{}",
            pstep_line(*loadcase + 1, self.increment, self.step + 1)
        )?;
        writeln!(
            out,
            "{}",
            cl_line(self.increment.max(1), self.time, self.nodes.len())
        )?;
        *loadcase += 1;
        writeln!(out, " -4  CONTACT     6    1")?;
        // The reference `.frd` files of `../test` (e.g. `contact18.frd.ref`,
        // `beamcontact.frd.ref`) describe the six values as the tensor
        // components XX, YY, ZZ, XY, YZ, ZX.  The checkout's `frd.c`
        // (lines 1673-1678) still carries the older scalar descriptor
        // `1 1 0 0`; the golden references are followed here.
        for (name, i, j) in [
            ("COPEN", 1, 1),
            ("CSLIP1", 2, 2),
            ("CSLIP2", 3, 3),
            ("CPRESS", 1, 2),
            ("CSHEAR1", 2, 3),
            ("CSHEAR2", 3, 1),
        ] {
            writeln!(out, " -5  {name:<12}{:>1}    {:>1}    {i}    {j}", 1, 4)?;
        }
        for record in &self.nodes {
            let Some(node) = model.nodes.get(record.node) else {
                continue;
            };
            write!(out, " -1{:>10}", node.id)?;
            for value in record.values {
                write!(out, "{}", frd_value_float(value))?;
            }
            writeln!(out)?;
        }
        writeln!(out, " -3")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two symmetric points on `z = 0`: the normal is `-z`, the normal stress
    /// `10`, the area `0.5` each; the total force is `10` in `+z` (the sign
    /// flip of `printoutcontact.f`) and the moment about the origin vanishes.
    #[test]
    fn symmetric_points_integrate_to_the_expected_total() {
        let points = [
            ContactPoint {
                coordinates: [0.0, 1.0, 0.0],
                normal: [0.0, 0.0, 1.0],
                area: 0.5,
                normal_stress: 10.0,
                shear_stress_1: 0.0,
                shear_stress_2: 0.0,
            },
            ContactPoint {
                coordinates: [0.0, -1.0, 0.0],
                normal: [0.0, 0.0, 1.0],
                area: 0.5,
                normal_stress: 10.0,
                shear_stress_1: 0.0,
                shear_stress_2: 0.0,
            },
        ];
        let forces =
            ContactForces::integrate(&points, ContactPrintKind::All, "Sslav", "Smast", 1.0);
        assert!((forces.area - 1.0).abs() < 1e-12);
        assert!((forces.force[0]).abs() < 1e-12);
        assert!((forces.force[1]).abs() < 1e-12);
        assert!((forces.force[2] - 10.0).abs() < 1e-12);
        assert!((forces.center[0]).abs() < 1e-12);
        assert!((forces.center[1]).abs() < 1e-12);
        assert!((forces.normal[2] - (-1.0)).abs() < 1e-12);
        assert!((forces.moment[0]).abs() < 1e-12);
        assert!((forces.moment[1]).abs() < 1e-12);
        assert!((forces.moment[2]).abs() < 1e-12);
    }

    #[test]
    fn normal_and_shear_labels_select_the_expected_component() {
        let points = [ContactPoint {
            coordinates: [0.0, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            area: 1.0,
            normal_stress: 3.0,
            shear_stress_1: 4.0,
            shear_stress_2: 0.0,
        }];
        let normal = ContactForces::integrate(&points, ContactPrintKind::Normal, "S", "M", 1.0);
        assert!((normal.force[2] - 3.0).abs() < 1e-12);
        let shear = ContactForces::integrate(&points, ContactPrintKind::Shear, "S", "M", 1.0);
        assert!(shear.force[2].abs() < 1e-12);
        // `t1` is flipped at `printoutcontact.f` lines 169-173.
        assert!((shear.force[0] + 4.0).abs() < 1e-12);
    }
}
