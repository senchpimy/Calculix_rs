//! Source-faithful explicit face-to-face penalty contact.
//!
//! `gencontelem_f2f.f` + `slavintpoints.f` + `spsringforc_f2f.f` generate one
//! spring per clipped slave/master integration point and freeze its local
//! coordinates, representative area and master normal at the start of every
//! increment.  The explicit selective spring scaling of
//! `calcstabletimeinccont.f` then makes each spring stiffness
//! `xk * min(1, (raw/dtset)^2)`, which is essential for `contact12`.

use ccx_contact::FaceContactPair;

#[derive(Clone, Debug, Default)]
struct FacePoint {
    slave_nodes: Vec<usize>,
    master_nodes: Vec<usize>,
    xi_s: f64,
    eta_s: f64,
    xi_m: f64,
    eta_m: f64,
    normal: [f64; 3],
    stiffness: f64,
}

/// Integration points generated for one explicit face pair at the start of an
/// increment.
#[derive(Clone, Debug, Default)]
pub(crate) struct SourceFaceRuntime {
    points: Vec<FacePoint>,
    m_eff: f64,
    raw_min: f64,
}

impl SourceFaceRuntime {
    /// Generate the source springs from the **previous converged**
    /// configuration (`vold` at the start of the increment).
    pub(crate) fn generate(
        pair: &FaceContactPair,
        coords: &[[f64; 3]],
        displacements: &[[f64; 3]],
        node_mass: &[f64],
        normal_penalty: f64,
    ) -> Option<Self> {
        let mut points = Vec::new();
        for slave_face in &pair.slave.faces {
            let slave_nodes = &slave_face.0;
            let n_s = slave_nodes.len();
            if !matches!(n_s, 4 | 8) {
                continue;
            }
            let x_s: Vec<[f64; 3]> = slave_nodes
                .iter()
                .map(|&node| add(coords[node], displacements[node]))
                .collect();
            let (xn, xn4) = slave_mean_normal(&x_s);
            let slave_poly = slave_polygon(&x_s, n_s)
                .into_iter()
                .map(|p| project_to_plane(p, xn, xn4))
                .collect::<Vec<_>>();
            for master_face in &pair.master.faces {
                let master_nodes = &master_face.0;
                let n_m = master_nodes.len();
                if !matches!(n_m, 4 | 8) {
                    continue;
                }
                let x_m: Vec<[f64; 3]> = master_nodes
                    .iter()
                    .map(|&node| add(coords[node], displacements[node]))
                    .collect();
                for polygon in master_polygons(&x_m, n_m) {
                    let polygon: Vec<[f64; 3]> = polygon
                        .iter()
                        .map(|&p| project_to_plane(p, xn, xn4))
                        .collect();
                    let clipped = clip_polygon(&slave_poly, &polygon, xn);
                    if clipped.len() < 3 {
                        continue;
                    }
                    let (center, triangles) = if clipped.len() == 3 {
                        (clipped[2], vec![(clipped[2], clipped[0], clipped[1])])
                    } else {
                        let center = average(&clipped);
                        let triangles = (0..clipped.len())
                            .map(|k| (center, clipped[k], clipped[(k + 1) % clipped.len()]))
                            .collect();
                        (center, triangles)
                    };
                    let _ = center;
                    for (a, b, c) in triangles {
                        let (xi0, eta0) = attach_line(&x_s, a, xn)?;
                        let (xi1, eta1) = attach_line(&x_s, b, xn)?;
                        let (xi2, eta2) = attach_line(&x_s, c, xn)?;
                        let area =
                            0.5 * ((xi1 - xi0) * (eta2 - eta0) - (xi2 - xi0) * (eta1 - eta0)).abs();
                        if area < 1.0e-4 {
                            continue;
                        }
                        for (gx, gy, gw) in GAUSS7.iter() {
                            let xi = xi0 * gx + xi1 * gy + xi2 * (1.0 - gx - gy);
                            let eta = eta0 * gx + eta1 * gy + eta2 * (1.0 - gx - gy);
                            let weight = 2.0 * area * gw;
                            let (ns, _) = shape8_values(xi, eta);
                            let mut p = [0.0; 3];
                            for (j, _node) in slave_nodes.iter().enumerate() {
                                p = add(p, scale(x_s[j], ns[j]));
                            }
                            let (xi_m, eta_m, pproj) = attach_2d(&x_m, p).unwrap_or((0.0, 0.0, p));
                            let (_, dm, em) = shape8_value_deriv(xi_m, eta_m, n_m);
                            let xsi = combine_deriv(&x_m, &dm);
                            let xeta = combine_deriv(&x_m, &em);
                            let normal = normalize(cross(xsi, xeta));
                            // source area: |xsj2| * local integration weight
                            let xsj2 = cross(xsi_slave(&x_s, xi, eta), xeta_slave(&x_s, xi, eta));
                            let area_phys = norm(xsj2) * weight;
                            let mut p_s = [0.0; 3];
                            for (j, _node) in slave_nodes.iter().enumerate() {
                                p_s = add(p_s, scale(x_s[j], ns[j]));
                            }
                            let clear = dot(sub(p_s, pproj), normal);
                            if !(clear.is_finite() && area_phys.is_finite()) {
                                continue;
                            }
                            // Explicit dynamics (`nmethod == 4`) only creates a
                            // spring for a negative clearance at generation.
                            // At exactly coincident flat faces the centroid
                            // of every clipped triangle is a rounding limit
                            // case; `gencontelem_f2f.f` rejects all of them
                            // (their source clearance is a tiny positive
                            // value), so mirror that for the centroid Gauss
                            // point.
                            if clear > 0.0 {
                                continue;
                            }
                            if (gx - 1.0 / 3.0).abs() < 1.0e-15
                                && (gy - 1.0 / 3.0).abs() < 1.0e-15
                                && clear.abs() < 1.0e-14
                            {
                                continue;
                            }
                            points.push(FacePoint {
                                slave_nodes: slave_nodes.clone(),
                                master_nodes: master_nodes.clone(),
                                xi_s: xi,
                                eta_s: eta,
                                xi_m,
                                eta_m,
                                normal,
                                stiffness: normal_penalty * area_phys,
                            });
                        }
                    }
                }
            }
        }
        if points.is_empty() {
            return Some(Self::default());
        }
        // `calcstabletimeinccont.f`: mean nodal mass on the slave and master
        // face, halved for the linear pressure-overclosure law.
        let first = &points[0];
        let mean = |nodes: &[usize]| {
            let total: f64 = nodes
                .iter()
                .map(|&node| node_mass.get(node).copied().unwrap_or(0.0))
                .sum();
            if nodes.is_empty() {
                0.0
            } else {
                total / nodes.len() as f64
            }
        };
        let mut mm = mean(&first.master_nodes) / 2.0;
        let mut ms = mean(&first.slave_nodes) / 2.0;
        if mm <= 0.0 {
            mm = ms;
        }
        if ms <= 0.0 {
            ms = mm;
        }
        let m_eff = if mm > 0.0 && ms > 0.0 {
            mm * ms / (mm + ms)
        } else {
            0.0
        };
        let mut raw_min = f64::INFINITY;
        for point in &points {
            if point.stiffness > 0.0 && m_eff > 0.0 {
                let raw = 0.1 * critom() * (m_eff / point.stiffness).sqrt();
                raw_min = raw_min.min(raw);
            }
        }
        if !raw_min.is_finite() {
            raw_min = f64::INFINITY;
        }
        Some(Self {
            points,
            m_eff,
            raw_min,
        })
    }

    /// Scaling factors of the current springs (`smscale` of
    /// `calcstabletimeinccont.f`).  The source only recomputes them when the
    /// number of contact elements increases; otherwise the previous factors
    /// are applied to the new spring order.
    pub(crate) fn scaling_factors(&self, dtset: Option<f64>) -> (bool, Vec<f64>) {
        let Some(dtset) = dtset.filter(|value| value.is_finite() && *value > 0.0) else {
            return (false, vec![1.0; self.points.len()]);
        };
        let threshold = dtset / 0.8;
        if self.raw_min >= threshold || self.m_eff <= 0.0 {
            return (false, vec![1.0; self.points.len()]);
        }
        let mut factors = Vec::with_capacity(self.points.len());
        for point in &self.points {
            if point.stiffness <= 0.0 {
                factors.push(1.0);
                continue;
            }
            let raw = 0.1 * critom() * (self.m_eff / point.stiffness).sqrt();
            factors.push(if raw < threshold {
                (raw / threshold) * (raw / threshold)
            } else {
                1.0
            });
        }
        (true, factors)
    }

    pub(crate) fn apply_scaling_factors(&mut self, factors: &[f64]) {
        for (point, factor) in self.points.iter_mut().zip(factors) {
            point.stiffness *= *factor;
        }
    }

    /// External contact force on every node of the generated springs at the
    /// current displacement.
    pub(crate) fn forces(
        &self,
        coords: &[[f64; 3]],
        displacements: &[[f64; 3]],
        node_count: usize,
    ) -> Vec<(usize, [f64; 3])> {
        let mut values = vec![[0.0; 3]; node_count];
        for point in &self.points {
            let n_m = point.master_nodes.len();
            let (ns, _) = shape8_values(point.xi_s, point.eta_s);
            let (nm, _) = shape8_values_for(point.xi_m, point.eta_m, n_m);
            let mut p_s = [0.0; 3];
            let mut p_m = [0.0; 3];
            for (j, &node) in point.slave_nodes.iter().enumerate() {
                if j >= ns.len() {
                    break;
                }
                p_s = add(p_s, scale(add(coords[node], displacements[node]), ns[j]));
            }
            for (j, &node) in point.master_nodes.iter().enumerate() {
                if j >= nm.len() {
                    break;
                }
                p_m = add(p_m, scale(add(coords[node], displacements[node]), nm[j]));
            }
            let clear = dot(sub(p_s, p_m), point.normal);
            let factor = point.stiffness * clear;
            let force = scale(point.normal, factor);
            for (j, &node) in point.slave_nodes.iter().enumerate() {
                if j < ns.len() {
                    values[node] = sub(values[node], scale(force, ns[j]));
                }
            }
            for (j, &node) in point.master_nodes.iter().enumerate() {
                if j < nm.len() {
                    values[node] = add(values[node], scale(force, nm[j]));
                }
            }
        }
        values
            .into_iter()
            .enumerate()
            .filter(|(_, force)| force[0] != 0.0 || force[1] != 0.0 || force[2] != 0.0)
            .collect()
    }

    #[allow(dead_code)]
    pub(crate) fn len(&self) -> usize {
        self.points.len()
    }
}

fn critom() -> f64 {
    let alpha: f64 = -0.05;
    let bet: f64 = (1.0 - alpha) * (1.0 - alpha) / 4.0;
    let gam: f64 = 0.5 - alpha;
    0.98 * (2.0 * (gam + 2.0 * alpha * (gam - bet))).sqrt() / (gam + 2.0 * alpha * (gam - bet))
}

const GAUSS7: [(f64, f64, f64); 7] = [
    (1.0 / 3.0, 1.0 / 3.0, 0.1125),
    (0.797426985353087, 0.101286507323456, 0.062969590272413),
    (0.101286507323456, 0.797426985353087, 0.062969590272413),
    (0.101286507323456, 0.101286507323456, 0.062969590272413),
    (0.470142064105115, 0.059715871789770, 0.066197076394253),
    (0.059715871789770, 0.470142064105115, 0.066197076394253),
    (0.470142064105115, 0.470142064105115, 0.066197076394253),
];

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: [f64; 3], f: f64) -> [f64; 3] {
    [a[0] * f, a[1] * f, a[2] * f]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}
fn normalize(a: [f64; 3]) -> [f64; 3] {
    let d = norm(a);
    if d > 0.0 { scale(a, 1.0 / d) } else { a }
}

fn average(points: &[[f64; 3]]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for p in points {
        out = add(out, *p);
    }
    scale(out, 1.0 / points.len() as f64)
}

/// Source `shape8q.f` shape values (iflag=1).
fn shape8_values(xi: f64, eta: f64) -> ([f64; 8], [f64; 8]) {
    let (n, dxi, _deta) = shape8_value_deriv(xi, eta, 8);
    (n, dxi)
    // unused second value is kept for the derivative call signature symmetry
}

fn shape8_value_deriv(xi: f64, eta: f64, nterms: usize) -> ([f64; 8], [f64; 8], [f64; 8]) {
    if nterms == 4 {
        let xip = 1.0 + xi;
        let xim = 1.0 - xi;
        let etp = 1.0 + eta;
        let etm = 1.0 - eta;
        let mut n = [0.0; 8];
        let mut d1 = [0.0; 8];
        let mut d2 = [0.0; 8];
        n[0] = xim * etm / 4.0;
        n[1] = xip * etm / 4.0;
        n[2] = xip * etp / 4.0;
        n[3] = xim * etp / 4.0;
        d1[0] = -etm / 4.0;
        d1[1] = etm / 4.0;
        d1[2] = etp / 4.0;
        d1[3] = -etp / 4.0;
        d2[0] = -xim / 4.0;
        d2[1] = -xip / 4.0;
        d2[2] = xip / 4.0;
        d2[3] = xim / 4.0;
        return (n, d1, d2);
    }
    let xip = 1.0 + xi;
    let xim = 1.0 - xi;
    let xim2 = xip * xim;
    let etp = 1.0 + eta;
    let etm = 1.0 - eta;
    let etm2 = etp * etm;
    let xipet = xi + eta;
    let ximet = xi - eta;
    let mut n = [0.0; 8];
    let mut d1 = [0.0; 8];
    let mut d2 = [0.0; 8];
    n[0] = xim * etm * (-xipet - 1.0) / 4.0;
    n[1] = xip * etm * (ximet - 1.0) / 4.0;
    n[2] = xip * etp * (xipet - 1.0) / 4.0;
    n[3] = xim * etp * (-ximet - 1.0) / 4.0;
    n[4] = xim2 * etm / 2.0;
    n[5] = xip * etm2 / 2.0;
    n[6] = xim2 * etp / 2.0;
    n[7] = xim * etm2 / 2.0;
    d1[0] = etm * (xi + xipet) / 4.0;
    d1[1] = etm * (xi + ximet) / 4.0;
    d1[2] = etp * (xi + xipet) / 4.0;
    d1[3] = etp * (xi + ximet) / 4.0;
    d1[4] = -xi * etm;
    d1[5] = etm2 / 2.0;
    d1[6] = -xi * etp;
    d1[7] = -etm2 / 2.0;
    d2[0] = xim * (eta + xipet) / 4.0;
    d2[1] = xip * (eta - ximet) / 4.0;
    d2[2] = xip * (eta + xipet) / 4.0;
    d2[3] = xim * (eta - ximet) / 4.0;
    d2[4] = -xim2 / 2.0;
    d2[5] = -eta * xip;
    d2[6] = xim2 / 2.0;
    d2[7] = -eta * xim;
    (n, d1, d2)
}

fn shape8_values_for(xi: f64, eta: f64, nterms: usize) -> ([f64; 8], [f64; 8]) {
    let (n, dxi, _) = shape8_value_deriv(xi, eta, nterms);
    (n, dxi)
}

fn combine_deriv(coords: &[[f64; 3]], d: &[f64; 8]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for i in 0..3 {
        let mut sum = 0.0;
        for (j, &value) in d.iter().enumerate() {
            if j < coords.len() {
                sum += coords[j][i] * value;
            }
        }
        out[i] = sum;
    }
    out
}

fn slave_mean_normal(coords: &[[f64; 3]]) -> ([f64; 3], f64) {
    let n = coords.len();
    let xquad = if n == 8 {
        vec![
            (-1.0, -1.0),
            (1.0, -1.0),
            (1.0, 1.0),
            (-1.0, 1.0),
            (0.0, -1.0),
            (1.0, 0.0),
            (0.0, 1.0),
            (-1.0, 0.0),
        ]
    } else {
        vec![(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
    };
    let mut normal = [0.0; 3];
    for (xi, eta) in xquad {
        let (_, dxi, deta) = shape8_value_deriv(xi, eta, n);
        let xsi = combine_deriv(coords, &dxi);
        let xeta = combine_deriv(coords, &deta);
        let nrm = normalize(cross(xsi, xeta));
        normal = add(normal, nrm);
    }
    let normal = normalize(normal);
    let midpoint = average(coords);
    (normal, -dot(normal, midpoint))
}

fn project_to_plane(p: [f64; 3], normal: [f64; 3], offset: f64) -> [f64; 3] {
    let al = -dot(normal, p) - offset;
    add(p, scale(normal, al))
}

fn slave_polygon(coords: &[[f64; 3]], nterms: usize) -> Vec<[f64; 3]> {
    if nterms == 4 {
        return coords.to_vec();
    }
    let half = nterms / 2;
    let mut out = Vec::with_capacity(nterms);
    for j in 0..half {
        out.push(coords[j]);
        out.push(coords[half + j]);
    }
    out
}

fn master_polygons(coords: &[[f64; 3]], nterms: usize) -> Vec<Vec<[f64; 3]>> {
    if nterms == 4 {
        return vec![coords.to_vec()];
    }
    vec![
        vec![coords[0], coords[4], coords[7]],
        vec![coords[4], coords[1], coords[5]],
        vec![coords[5], coords[2], coords[6]],
        vec![coords[6], coords[3], coords[7]],
        vec![coords[4], coords[5], coords[6], coords[7]],
    ]
}

fn clip_polygon(slave: &[[f64; 3]], master: &[[f64; 3]], xn: [f64; 3]) -> Vec<[f64; 3]> {
    let mut out = slave.to_vec();
    let n = master.len();
    for i in 0..n {
        let a = master[i];
        let b = master[(i + 1) % n];
        let c = master[(i + 2) % n];
        let cedge = sub(b, a);
        let mut xcp = normalize(cross(xn, cedge));
        let mut t = -dot(xcp, a);
        if dot(xcp, c) + t > 0.0 {
            t = -t;
            xcp = scale(xcp, -1.0);
        }
        let mut next = Vec::new();
        let len = out.len();
        for j in 0..len {
            // `sutherland_hodgman.f`: `modf(nvertex,j)` starts at the last
            // vertex for j=0 and then walks forward, i.e. (v_last, v_first).
            let pa = out[(j + len - 1) % len];
            let pb = out[j];
            let da = dot(xcp, pa) + t;
            let db = dot(xcp, pb) + t;
            if da <= 1.0e-12 {
                if db <= 1.0e-12 {
                    next.push(pb);
                } else if da.abs() > 1.0e-10 {
                    let inter = add(pa, scale(sub(pb, pa), da / (da - db)));
                    if norm(sub(inter, pa)) > 1.0e-11 {
                        next.push(inter);
                    }
                }
            } else if db <= 1.0e-12 {
                if db.abs() < 1.0e-10 {
                    next.push(pb);
                } else {
                    let inter = add(pa, scale(sub(pb, pa), da / (da - db)));
                    next.push(inter);
                    if norm(sub(pb, inter)) > 1.0e-11 {
                        next.push(pb);
                    }
                }
            }
        }
        out = next;
        if out.len() < 3 {
            break;
        }
    }
    out
}

fn ratio_line(nterms: usize, xi: f64, eta: f64) -> Vec<f64> {
    match nterms {
        4 => {
            let xip = (1.0 + xi) / 4.0;
            let xim = (1.0 - xi) / 4.0;
            let etp = 1.0 + eta;
            let etm = 1.0 - eta;
            vec![xim * etm, xip * etm, xip * etp, xim * etp]
        }
        8 => {
            let xip = 1.0 + xi;
            let mut xim = 1.0 - xi;
            let xim2 = xip * xim / 2.0;
            let etp = 1.0 + eta;
            let etm = 1.0 - eta;
            let etm2 = etp * etm / 2.0;
            let mut ratio = vec![0.0; 8];
            ratio[4] = xim2 * etm;
            ratio[5] = xip * etm2;
            ratio[6] = xim2 * etp;
            ratio[7] = xim * etm2;
            xim /= 4.0;
            let xip4 = xip / 4.0;
            ratio[0] = xim * etm * (-xi - etp);
            ratio[1] = xip4 * etm * (xi - etp);
            ratio[2] = xip4 * etp * (xi - etm);
            ratio[3] = xim * etp * (-xi - etm);
            ratio
        }
        _ => Vec::new(),
    }
}

fn dist_line(coords: &[[f64; 3]], pnode: [f64; 3], xn: [f64; 3], xi: f64, eta: f64) -> f64 {
    let ratio = ratio_line(coords.len(), xi, eta);
    let mut p = [0.0; 3];
    for i in 0..3 {
        let mut sum = 0.0;
        for (j, &r) in ratio.iter().enumerate() {
            sum += coords[j][i] * r;
        }
        p[i] = sum;
    }
    let mut coeff = 0.0;
    for i in 0..3 {
        coeff += xn[i] * (p[i] - pnode[i]);
    }
    let mut dist = 0.0;
    for i in 0..3 {
        let d = p[i] - pnode[i] - coeff * xn[i];
        dist += d * d;
    }
    dist
}

fn attach_line(coords: &[[f64; 3]], pnode: [f64; 3], xn: [f64; 3]) -> Option<(f64, f64)> {
    if !matches!(coords.len(), 4 | 8) {
        return None;
    }
    let mut center_xi = 0.0;
    let mut center_eta = 0.0;
    let mut distmin = dist_line(coords, pnode, xn, center_xi, center_eta);
    let mut d1 = 1.0;
    for _ in 0..6 {
        d1 /= 10.0;
        let mut imin = 0i32;
        let mut jmin = 0i32;
        for i in -1..=1 {
            for j in -1..=1 {
                if i == 0 && j == 0 {
                    continue;
                }
                let xi = center_xi + i as f64 * d1;
                let eta = center_eta + j as f64 * d1;
                if (-1.0..=1.0).contains(&xi) && (-1.0..=1.0).contains(&eta) {
                    let dist = dist_line(coords, pnode, xn, xi, eta);
                    if dist < distmin {
                        distmin = dist;
                        imin = i;
                        jmin = j;
                    }
                }
            }
        }
        loop {
            if imin == 0 && jmin == 0 {
                break;
            }
            center_xi += imin as f64 * d1;
            center_eta += jmin as f64 * d1;
            let im = imin;
            let jm = jmin;
            imin = 0;
            jmin = 0;
            for i in -1..=1 {
                for j in -1..=1 {
                    if i + im < -1 || i + im > 1 || j + jm < -1 || j + jm > 1 {
                        let xi = center_xi + i as f64 * d1;
                        let eta = center_eta + j as f64 * d1;
                        if (-1.0..=1.0).contains(&xi) && (-1.0..=1.0).contains(&eta) {
                            let dist = dist_line(coords, pnode, xn, xi, eta);
                            if dist < distmin {
                                distmin = dist;
                                imin = i;
                                jmin = j;
                            }
                        }
                    }
                }
            }
        }
    }
    Some((center_xi, center_eta))
}

fn ratio_2d(nterms: usize, xi: f64, eta: f64) -> Vec<f64> {
    match nterms {
        4 => {
            let xip = (1.0 + xi) / 4.0;
            let xim = (1.0 - xi) / 4.0;
            let etp = 1.0 + eta;
            let etm = 1.0 - eta;
            vec![xim * etm, xip * etm, xip * etp, xim * etp]
        }
        8 => {
            let xip = 1.0 + xi;
            let mut xim = 1.0 - xi;
            let xim2 = xip * xim / 2.0;
            let etp = 1.0 + eta;
            let etm = 1.0 - eta;
            let etm2 = etp * etm / 2.0;
            let mut ratio = vec![0.0; 8];
            ratio[4] = xim2 * etm;
            ratio[5] = xip * etm2;
            ratio[6] = xim2 * etp;
            ratio[7] = xim * etm2;
            xim /= 4.0;
            let xip4 = xip / 4.0;
            ratio[0] = xim * etm * (-xi - etp);
            ratio[1] = xip4 * etm * (xi - etp);
            ratio[2] = xip4 * etp * (xi - etm);
            ratio[3] = xim * etp * (-xi - etm);
            ratio
        }
        _ => Vec::new(),
    }
}

fn dist_2d(coords: &[[f64; 3]], pnode: [f64; 3], xi: f64, eta: f64) -> (f64, [f64; 3]) {
    let ratio = ratio_2d(coords.len(), xi, eta);
    let mut p = [0.0; 3];
    for i in 0..3 {
        let mut sum = 0.0;
        for (j, &r) in ratio.iter().enumerate() {
            sum += coords[j][i] * r;
        }
        p[i] = sum;
    }
    let mut d = 0.0;
    for i in 0..3 {
        let value = pnode[i] - p[i];
        d += value * value;
    }
    (d, p)
}

fn attach_2d(coords: &[[f64; 3]], pnode: [f64; 3]) -> Option<(f64, f64, [f64; 3])> {
    if !matches!(coords.len(), 4 | 8) {
        return None;
    }
    let mut center_xi = 0.0;
    let mut center_eta = 0.0;
    let (mut distmin, mut pmin) = dist_2d(coords, pnode, center_xi, center_eta);
    let mut d1 = 1.0;
    for _ in 0..8 {
        d1 /= 10.0;
        let mut imin = 0i32;
        let mut jmin = 0i32;
        for i in -1..=1 {
            for j in -1..=1 {
                if i == 0 && j == 0 {
                    continue;
                }
                let xi = center_xi + i as f64 * d1;
                let eta = center_eta + j as f64 * d1;
                if (-1.0..=1.0).contains(&xi) && (-1.0..=1.0).contains(&eta) {
                    let (dist, p) = dist_2d(coords, pnode, xi, eta);
                    if dist < distmin {
                        distmin = dist;
                        pmin = p;
                        imin = i;
                        jmin = j;
                    }
                }
            }
        }
        loop {
            if imin == 0 && jmin == 0 {
                break;
            }
            center_xi += imin as f64 * d1;
            center_eta += jmin as f64 * d1;
            let im = imin;
            let jm = jmin;
            imin = 0;
            jmin = 0;
            for i in -1..=1 {
                for j in -1..=1 {
                    if i + im < -1 || i + im > 1 || j + jm < -1 || j + jm > 1 {
                        let xi = center_xi + i as f64 * d1;
                        let eta = center_eta + j as f64 * d1;
                        if (-1.0..=1.0).contains(&xi) && (-1.0..=1.0).contains(&eta) {
                            let (dist, p) = dist_2d(coords, pnode, xi, eta);
                            if dist < distmin {
                                distmin = dist;
                                pmin = p;
                                imin = i;
                                jmin = j;
                            }
                        }
                    }
                }
            }
        }
    }
    Some((center_xi, center_eta, pmin))
}

fn xsi_slave(coords: &[[f64; 3]], xi: f64, eta: f64) -> [f64; 3] {
    let n = coords.len();
    let (_, dxi, _) = shape8_value_deriv(xi, eta, n);
    combine_deriv(coords, &dxi)
}
fn xeta_slave(coords: &[[f64; 3]], xi: f64, eta: f64) -> [f64; 3] {
    let n = coords.len();
    let (_, _, deta) = shape8_value_deriv(xi, eta, n);
    combine_deriv(coords, &deta)
}
