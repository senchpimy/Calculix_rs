//! Writers for the secondary CalculiX text files.
//!
//! The layouts are taken from the original sources:
//!
//! * [`write_cvg`] — `src/writecvg.f` plus the header written in
//!   `src/openfile.f`;
//! * [`write_sta`] — `src/writesta.f` plus the header written in
//!   `src/openfile.f`;
//! * [`write_12d`] — `src/gen3delem.f` (the `.12d` file describing the
//!   1-D/2-D to 3-D expansion);
//! * [`write_mtx`] — `src/writesubmatrix.f` (substructure matrix, `jmax=1`
//!   "USER ELEMENT" flavour);
//! * [`write_rfn`] — the refined-mesh input deck of `src/writerefinemesh.f`
//!   (`jobname.rfn.inp`, read back by `src/calinput_rfn.f`).
//!
//! No `.12d`, `.cvg`, `.sta`, `.mtx` or `.rfn` file exists in `../test`, so
//! the formats were verified against the `FORMAT` statements (and, for the
//! list-directed statements, against the output of GNU Fortran 16 for the
//! same statements). This is noted per writer.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use ccx_model::{ElementType, Model, StepResult};

/// One row of the `.cvg` file.
///
/// CalculiX writes nine columns per iteration; this reduced row carries the
/// four values the Rust solver exposes. The remaining columns are written as
/// `0` and the attempt number as `1` (see [`write_cvg`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConvergenceRow {
    pub step: usize,
    pub increment: usize,
    pub iterations: usize,
    pub residual: f64,
}

/// One row of the `.sta` file.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StaRow {
    pub step: usize,
    pub increment: usize,
    /// Total time at the end of the increment.
    pub time: f64,
    /// Time increment (`dtime`).
    pub dt: f64,
    pub iterations: usize,
}

/// Write the `.cvg` convergence file.
///
/// The header is the one `openfile.f` writes when the file is created. Each
/// row follows `writecvg.f`
/// (`format(2x,i4,2x,i4,2x,i4,2x,i4,2x,i7,4(1x,e11.4))`): step, increment,
/// attempt, iteration, contact elements, residual force, correction
/// displacement, residual flux and temperature correction.
///
/// Deviation: [`ConvergenceRow`] only stores four values, so the attempt
/// column is written as `1`, the contact element count as `0` and the
/// correction/flux/temperature columns as `0`.
pub fn write_cvg(path: &Path, rows: &[ConvergenceRow]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    writeln!(out, "SUMMARY OF C0NVERGENCE INFORMATION")?;
    writeln!(
        out,
        "  STEP   INC  ATT   ITER     CONT.   RESID.        CORR.       RESID.      CORR."
    )?;
    writeln!(
        out,
        "                              EL.    FORCE         DISP        FLUX        TEMP."
    )?;
    writeln!(
        out,
        "                              (#)     (%)           (%)         (%)         (%)"
    )?;
    let zero = format!(" {}", fortran_e(0.0, 4, 11));
    for row in rows {
        writeln!(
            out,
            "  {:>4}  {:>4}  {:>4}  {:>4}  {:>7} {}{zero}{zero}{zero}",
            row.step,
            row.increment,
            1,
            row.iterations,
            0,
            fortran_e(row.residual, 4, 11),
        )?;
    }
    out.flush()
}

/// Write the `.sta` increment summary.
///
/// The header is written by `openfile.f`; each row follows `writesta.f`
/// (`format(1x,i5,1x,i10,2(1x,i5),3(1x,e13.6))`).
///
/// Deviation: [`StaRow`] has no separate step-start time, so the `STEP TIME`
/// column repeats the total time; the attempt (`ATT`) column is written as
/// `1` because the reduced row does not track attempts.
pub fn write_sta(path: &Path, rows: &[StaRow]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    writeln!(out, "SUMMARY OF JOB INFORMATION")?;
    writeln!(
        out,
        "  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME          INC TIME"
    )?;
    for row in rows {
        writeln!(
            out,
            " {:>5} {:>10} {:>5} {:>5} {} {} {}",
            row.step,
            row.increment,
            1,
            row.iterations,
            fortran_e(row.time, 6, 13),
            fortran_e(row.time, 6, 13),
            fortran_e(row.dt, 6, 13),
        )?;
    }
    out.flush()
}

/// Write the `.12d` expansion-description file (`gen3delem.f`).
///
/// For every 1-D/2-D element the original writes the expanded 3-D label, the
/// expanded connectivity and the original connectivity. The Rust port does
/// not perform the `gen3dfrom1d`/`gen3dfrom2d` expansion (no extra nodes
/// exist in [`Model`]), so both node lists contain the original connectivity.
/// The element labels and the expansion targets are reproduced exactly.
///
/// `results` is accepted for symmetry with the other writers; the original
/// file is written once, when the mesh is expanded, and contains no results.
pub fn write_12d(path: &Path, model: &Model, _results: &[StepResult]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    for element in &model.elements {
        let Some(target) = expanded_label(&element.etype) else {
            continue;
        };
        let ids: Vec<i32> = element
            .nodes
            .iter()
            .filter_map(|&n| model.nodes.get(n).map(|node| node.id))
            .collect();
        writeln!(
            out,
            " ELEMENT {:>12} with label \"{:<8}\" and with nodes:",
            element.id,
            element.etype.name()
        )?;
        write_node_chunks(&mut out, &ids)?;
        writeln!(
            out,
            "  is expanded into a \"{target:<8}\" element with topology:"
        )?;
        write_node_chunks(&mut out, &ids)?;
        writeln!(out)?;
    }
    out.flush()
}

fn write_node_chunks<W: Write>(out: &mut W, ids: &[i32]) -> io::Result<()> {
    for chunk in ids.chunks(10) {
        for id in chunk {
            write!(out, " {id:>10}")?;
        }
        writeln!(out)?;
    }
    Ok(())
}

/// Expanded 3-D label from the table in `gen3delem.f`.
///
/// Elements without an entry in that table are not written, matching the
/// original (which only writes the file for expanded elements with a
/// mapping).
fn expanded_label(etype: &ElementType) -> Option<&'static str> {
    use ElementType::*;
    Some(match etype {
        CPS3 => "C3D6  S",
        CPS4R => "C3D8R S",
        CPS4 => "C3D8  S",
        CPS6 => "C3D15 S",
        CPS8R => "C3D20RS",
        CPS8 => "C3D20 S",
        CPE3 => "C3D6  E",
        CPE4R => "C3D8R E",
        CPE4 => "C3D8  E",
        CPE6 => "C3D15 E",
        CPE8R => "C3D20RE",
        CPE8 => "C3D20 E",
        S3 => "C3D6  L",
        S4R => "C3D8R L",
        S4 => "C3D8I L",
        S6 => "C3D15 L",
        S8R => "C3D20RL",
        S8 => "C3D20 L",
        B31R => "C3D8R B",
        B31 => "C3D8I B",
        T3D2 => "C3D8I B",
        B32R => "C3D20RB",
        B32 => "C3D20 B",
        _ => return None,
    })
}

/// Write a substructure matrix in the `.mtx` "USER ELEMENT" format.
///
/// This reproduces the `jmax(1)==1` branch of `writesubmatrix.f`: header,
/// node list, retained-dof list and the lower triangle of the matrix, four
/// values per line (`e20.13` followed by a comma).
///
/// The node numbers are `1..=n` and every node keeps dof 1, because the
/// writer contract only receives the matrix and its order (the original
/// writes the substructure's retained node/dof labels).
pub fn write_mtx(path: &Path, matrix: &[f64], n: usize) -> io::Result<()> {
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "matrix order must be positive",
        ));
    }
    if matrix.len() != n * n {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "matrix has {} entries, expected {} for order {n}",
                matrix.len(),
                n * n
            ),
        ));
    }
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);
    writeln!(out, "**")?;
    writeln!(out, "** GENERATION OF SUBSTRUCTURE")?;
    writeln!(out, "*USER ELEMENT,NODES= {n:>10},LINEAR")?;
    writeln!(out, "** ELEMENT NODES")?;
    for chunk in (1..=n).collect::<Vec<_>>().chunks(10) {
        write!(out, "**")?;
        for node in chunk {
            write!(out, "{node:>10},")?;
        }
        writeln!(out)?;
    }
    writeln!(out, "{:>10}", 1)?;
    for node in 2..=n {
        writeln!(out, "{node:>10},{:>10}", 1)?;
    }
    writeln!(out, "*MATRIX,TYPE=STIFFNESS")?;
    // Column-major lower triangle, like `write(12,108) (submatrix(i,j),i=1,j)`.
    for j in 0..n {
        let mut written = 0;
        for i in 0..=j {
            write!(out, "{},", fortran_e(matrix[i * n + j], 13, 20))?;
            written += 1;
            if written % 4 == 0 {
                writeln!(out)?;
            }
        }
        if written % 4 != 0 {
            writeln!(out)?;
        }
    }
    out.flush()
}

/// Write a refined mesh in the input format read by `calinput_rfn.f`.
///
/// `error` holds one value per model element and `target` the refinement
/// limit. Following `*REFINE MESH`, an element is refined when
/// `error[i] >= target`. Linear tetrahedra (`C3D4`) are split into eight
/// sub-tetrahedra by inserting the six edge midpoints, which is the
/// red-refinement used by `refine.f`/`cattet.f`. Every child record carries
/// `PARENT=<parent element id>`; elements that are kept unchanged carry
/// `PARENT=0`.
///
/// Limitations (documented, not guessed): quadratic tetrahedra would need
/// quarter-point nodes and other element types need their own refinement
/// templates, so they are written unchanged even when they exceed `target`.
/// The refined mesh is not checked for conformity at the boundary between
/// refined and unrefined regions.
pub fn write_rfn(path: &Path, model: &Model, error: &[f64], target: f64) -> io::Result<()> {
    if error.len() != model.elements.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "error array has {} entries, expected {} (one per element)",
                error.len(),
                model.elements.len()
            ),
        ));
    }
    let file = File::create(path)?;
    let mut out = BufWriter::new(file);

    let mut next_node = model.nodes.iter().map(|n| n.id).max().unwrap_or(0) + 1;
    let mut midpoint_ids: HashMap<(usize, usize), i32> = HashMap::new();
    let mut new_nodes: Vec<(i32, [f64; 3])> = Vec::new();

    // Refined children per parent element, computed first so that the `*NODE`
    // block can be written before the element blocks.
    let mut blocks: Vec<ElementBlock> = Vec::with_capacity(model.elements.len());
    for (index, element) in model.elements.iter().enumerate() {
        let refine = element.etype == ElementType::C3D4
            && element.nodes.len() == 4
            && error[index] >= target;
        if !refine {
            blocks.push(ElementBlock::Unchanged {
                id: element.id,
                etype: element.etype.clone(),
                nodes: element
                    .nodes
                    .iter()
                    .filter_map(|&n| model.nodes.get(n).map(|node| node.id))
                    .collect(),
            });
            continue;
        }
        let corners: [[f64; 3]; 4] = std::array::from_fn(|k| model.nodes[element.nodes[k]].x);
        let mut midpoints = [[0.0_f64; 3]; 6];
        let mut mids = [0_i32; 6];
        for (m, (a, b)) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
            .into_iter()
            .enumerate()
        {
            let key = if a < b { (a, b) } else { (b, a) };
            let id = *midpoint_ids.entry(key).or_insert_with(|| {
                let id = next_node;
                next_node += 1;
                let point = [
                    0.5 * (corners[a][0] + corners[b][0]),
                    0.5 * (corners[a][1] + corners[b][1]),
                    0.5 * (corners[a][2] + corners[b][2]),
                ];
                new_nodes.push((id, point));
                id
            });
            mids[m] = id;
            midpoints[m] = [
                0.5 * (corners[a][0] + corners[b][0]),
                0.5 * (corners[a][1] + corners[b][1]),
                0.5 * (corners[a][2] + corners[b][2]),
            ];
        }
        let v = [0, 1, 2, 3].map(|k| model.nodes[element.nodes[k]].id);
        // Map the ids used by the child template to their coordinates so the
        // orientation can be checked.
        let mut coordinates: HashMap<i32, [f64; 3]> = HashMap::new();
        for k in 0..4 {
            coordinates.insert(v[k], corners[k]);
        }
        for m in 0..6 {
            coordinates.insert(mids[m], midpoints[m]);
        }
        // The eight-tetrahedron split of a tetrahedron (four corner tets and
        // an octahedron split along the 0-1 / 2-3 diagonal).
        let mut children: Vec<[i32; 4]> = vec![
            [v[0], mids[0], mids[1], mids[2]],
            [v[1], mids[0], mids[3], mids[4]],
            [v[2], mids[1], mids[3], mids[5]],
            [v[3], mids[2], mids[4], mids[5]],
            [mids[0], mids[1], mids[3], mids[5]],
            [mids[0], mids[3], mids[4], mids[5]],
            [mids[0], mids[4], mids[2], mids[5]],
            [mids[0], mids[2], mids[1], mids[5]],
        ];
        for child in &mut children {
            if tet_volume(child, &coordinates) < 0.0 {
                child.swap(1, 2);
            }
        }
        blocks.push(ElementBlock::Children {
            parent: element.id,
            children,
        });
    }

    writeln!(out, "*NODE")?;
    for node in &model.nodes {
        writeln!(
            out,
            "{:>10},{},{},{}",
            node.id,
            fortran_e(node.x[0], 13, 20),
            fortran_e(node.x[1], 13, 20),
            fortran_e(node.x[2], 13, 20)
        )?;
    }
    for (id, point) in &new_nodes {
        writeln!(
            out,
            "{:>10},{},{},{}",
            id,
            fortran_e(point[0], 13, 20),
            fortran_e(point[1], 13, 20),
            fortran_e(point[2], 13, 20)
        )?;
    }

    let mut next_element = model.elements.iter().map(|e| e.id).max().unwrap_or(0) + 1;
    for block in &blocks {
        match block {
            ElementBlock::Unchanged { id, etype, nodes } => {
                writeln!(out, " *ELEMENT,PARENT=0,TYPE={}", etype.name())?;
                write_element_record(&mut out, *id, nodes)?;
            }
            ElementBlock::Children { parent, children } => {
                for child in children {
                    writeln!(out, " *ELEMENT,PARENT={parent},TYPE=C3D4")?;
                    write_element_record(&mut out, next_element, child)?;
                    next_element += 1;
                }
            }
        }
    }
    out.flush()
}

enum ElementBlock {
    Unchanged {
        id: i32,
        etype: ElementType,
        nodes: Vec<i32>,
    },
    Children {
        parent: i32,
        children: Vec<[i32; 4]>,
    },
}

fn write_element_record<W: Write>(out: &mut W, id: i32, nodes: &[i32]) -> io::Result<()> {
    for chunk in (0..nodes.len()).collect::<Vec<_>>().chunks(11) {
        if chunk[0] == 0 {
            write!(out, "{id:>10},")?;
        }
        for &k in chunk {
            write!(out, "{:>10},", nodes[k])?;
        }
        writeln!(out)?;
    }
    Ok(())
}

/// Signed volume of a tetrahedron given the coordinates of its four nodes.
fn tet_volume(child: &[i32; 4], coordinates: &HashMap<i32, [f64; 3]>) -> f64 {
    let (Some(&a), Some(&b), Some(&c), Some(&d)) = (
        coordinates.get(&child[0]),
        coordinates.get(&child[1]),
        coordinates.get(&child[2]),
        coordinates.get(&child[3]),
    ) else {
        return 0.0;
    };
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let ad = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    let cross = [
        ac[1] * ad[2] - ac[2] * ad[1],
        ac[2] * ad[0] - ac[0] * ad[2],
        ac[0] * ad[1] - ac[1] * ad[0],
    ];
    ab[0] * cross[0] + ab[1] * cross[1] + ab[2] * cross[2]
}

// ---------------------------------------------------------------------------
// Fortran edit descriptors
// ---------------------------------------------------------------------------

/// Fortran `Ew.d` edit descriptor (`0.ddddddE+ee`), as produced by gfortran.
///
/// The exponent is always written with two digits (`E+00`, `E-01`), exactly
/// like `writecvg.f`/`writesta.f`/`writesubmatrix.f`.
pub(crate) fn fortran_e(value: f64, decimals: usize, width: usize) -> String {
    if !value.is_finite() {
        return format!("{value:>width$}");
    }
    let sign = if value.is_sign_negative() { '-' } else { ' ' };
    let magnitude = value.abs();
    if magnitude == 0.0 {
        let body = format!("{sign}0.{}E+00", "0".repeat(decimals));
        return if body.len() >= width {
            body
        } else {
            format!("{body:>width$}")
        };
    }
    let mantissa = format!("{magnitude:.*e}", decimals);
    let Some((digits, exponent)) = mantissa.split_once('e') else {
        return format!("{value:>width$}");
    };
    let Ok(exponent) = exponent.parse::<i32>() else {
        return format!("{value:>width$}");
    };
    let Ok(digits) = digits.parse::<f64>() else {
        return format!("{value:>width$}");
    };
    let exponent = exponent + 1;
    let digits = digits / 10.0;
    let exp_sign = if exponent < 0 { '-' } else { '+' };
    let body = format!("{sign}{digits:.decimals$}E{exp_sign}{:02}", exponent.abs());
    if body.len() >= width {
        body
    } else {
        format!("{body:>width$}")
    }
}
