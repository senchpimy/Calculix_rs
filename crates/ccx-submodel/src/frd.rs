//! Minimal reader for the ASCII FRD (CalculiX GraphiX) result files.
//!
//! Only what submodeling needs is parsed: the node block (`2C`) is validated
//! and skipped, the element block (`3C`) is skipped, and the nodal datasets
//! `-4 DISP` and `-4 NDTEMP` of the requested step are collected.
//!
//! # Format
//!
//! The layout follows `../src/frd.c` (writer) and `../src/readfrd.c`
//! (reader); columns are 1-based as in those files:
//!
//! * `2C` block header: `2C` in columns 4-5, the announced number of nodes in
//!   columns 25-36, the format flag in columns 74-75 (`1` = ASCII, `2`/`3` =
//!   binary, which this reader rejects).
//! * Node records: ` -1` in columns 1-3, node id in 4-13 (format 1) and the
//!   three coordinates in 12-column fields starting at column 14.
//! * Dataset header `100C`: dataset name in 7-12, value (time / frequency) in
//!   13-24, number of nodes in 25-36, analysis type in 57-58, step number in
//!   59-63, format flag in 74-75.
//! * The `1PSTEP` directory line preceding a dataset stores the **global
//!   step** in columns 49-60.  `../src/getglobalresults.c` uses that number
//!   (not the `100C` step) to select the step of a submodel, so it takes
//!   precedence here.
//! * `-4` line: dataset name in 6-13, number of components in 14-18, the
//!   data type in 19-23.
//! * `-5` lines: one per component.  The sixth field (`iexist`) is `1` for a
//!   derived component such as `ALL`, which is *not* written to the data
//!   lines (`../src/readfrd.c` only counts `iexist != 1`).  The number of
//!   stored values per node is therefore the number of `-5` lines without
//!   that flag.
//! * Data records: ` -1` + node id + up to six 12-column values, optional
//!   ` -2` continuation records with six more values each, terminated by
//!   ` -3`.
//!
//! Records are split with a tolerant scanner that accepts the fixed-column
//! output of CalculiX (where e.g. `-1.85714E-06` can directly follow the node
//! id without a blank) as well as short records with missing trailing columns.
//! Node ids may appear in any order; later duplicates overwrite earlier ones.
//!
//! Binary FRD files (`format flag` 2 or 3) are not supported: they are not
//! produced by default (`*NODE FILE, OUTPUT=3D` writes ASCII unless
//! `OUTPUT=BINARY` is requested on the command line) and submodel decks in
//! `../test` reference the ASCII format.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::error::SubmodelError;

/// Nodal results of one FRD step.
///
/// Keys are the **node ids written in the FRD file** (not 0-based indices).
/// CalculiX keeps the last dataset of a given kind inside a step
/// (`../src/getglobalresults.c`), which is reproduced here.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FrdField {
    /// Global step number (`1PSTEP`), 1-based.
    pub step: usize,
    /// Time (static) or frequency (modal) of the selected dataset.
    pub time: f64,
    /// `DISP` values by node id.
    pub displacements: HashMap<i32, [f64; 3]>,
    /// `NDTEMP` values by node id.
    pub temperatures: HashMap<i32, f64>,
}

impl FrdField {
    /// True when at least one displacement vector was read.
    pub fn has_displacements(&self) -> bool {
        !self.displacements.is_empty()
    }

    /// True when at least one temperature was read.
    pub fn has_temperatures(&self) -> bool {
        !self.temperatures.is_empty()
    }
}

/// Read the `DISP` and `NDTEMP` nodal results of one FRD step.
///
/// `step` is the 1-based global step number written in the `1PSTEP` header
/// (the same value used by `*BOUNDARY, SUBMODEL, STEP=n` in CalculiX).
/// `step == 0` selects the last step present in the file.
///
/// A step that contains neither a displacement nor a temperature dataset is
/// reported as [`SubmodelError::StepNotFound`]; a missing `DISP` or `NDTEMP`
/// block alone is *not* an error here (the corresponding map stays empty and
/// the interpolation entry points report [`SubmodelError::NoDisplacements`]
/// or [`SubmodelError::NoTemperatures`]).
pub fn read_frd_field(path: &Path, step: usize) -> Result<FrdField, SubmodelError> {
    let text = std::fs::read_to_string(path).map_err(|source| SubmodelError::Io {
        path: PathBuf::from(path),
        source,
    })?;
    let lines: Vec<&str> = text.lines().collect();

    let target = if step == 0 { last_step(&lines) } else { step };
    if target == 0 {
        return Err(SubmodelError::StepNotFound { step });
    }

    let mut reader = FieldReader::new(target);
    for (index, line) in lines.iter().enumerate() {
        reader.feed(index + 1, line)?;
    }
    reader.finish()
}

/// Highest step number found in the `1PSTEP` headers (falling back to the
/// `100C` step number when no directory header exists).
fn last_step(lines: &[&str]) -> usize {
    let mut best = 0;
    let mut from_pstep = false;
    for line in lines {
        let trimmed = line.trim_start();
        if trimmed.starts_with("1PSTEP")
            && let Some(step) = pstep_number(line)
        {
            best = best.max(step);
            from_pstep = true;
        }
    }
    if from_pstep {
        return best;
    }
    for line in lines {
        if line.trim_start().starts_with("100C")
            && let Some(step) = fixed_usize(line, 58, 63)
        {
            best = best.max(step);
        }
    }
    best
}

/// Parse the global step of a `1PSTEP` directory line (columns 49-60).
fn pstep_number(line: &str) -> Option<usize> {
    fixed_usize(line, 48, 60).or_else(|| {
        // Tolerant fallback: the last integer on the line is the global step.
        tokens(line.trim_start().trim_start_matches("1PSTEP"))
            .iter()
            .filter_map(|t| t.parse::<i64>().ok())
            .rfind(|v| *v > 0)
            .map(|v| v as usize)
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Block {
    Idle,
    Nodes,
    Elements,
    Dataset,
}

/// One nodal dataset while it is being read.
#[derive(Debug)]
struct Dataset {
    name: String,
    step: usize,
    time: f64,
    /// Finished records: (line number, node id, values).
    records: Vec<(usize, i32, Vec<f64>)>,
    pending: Option<(usize, i32, Vec<f64>)>,
}

struct FieldReader {
    target: usize,
    step: usize,
    time: f64,
    displacements: HashMap<i32, [f64; 3]>,
    temperatures: HashMap<i32, f64>,
    found: bool,
    block: Block,
    pstep: Option<usize>,
    dataset: Option<Dataset>,
    /// Line number where the currently open block started (for truncation
    /// errors).
    block_start: usize,
}

impl FieldReader {
    fn new(target: usize) -> Self {
        Self {
            target,
            step: target,
            time: 0.0,
            displacements: HashMap::new(),
            temperatures: HashMap::new(),
            found: false,
            block: Block::Idle,
            pstep: None,
            dataset: None,
            block_start: 0,
        }
    }

    fn error<T>(line: usize, message: impl Into<String>) -> Result<T, SubmodelError> {
        Err(SubmodelError::FrdFormat {
            line,
            message: message.into(),
        })
    }

    fn feed(&mut self, line_no: usize, line: &str) -> Result<(), SubmodelError> {
        let trimmed = line.trim_start();
        if trimmed.is_empty() {
            return Ok(());
        }

        if trimmed.starts_with("9999") {
            return self.close_open_block(line_no);
        }

        if trimmed.starts_with("1PSTEP") {
            self.pstep = pstep_number(line);
            return Ok(());
        }

        if trimmed.starts_with("100C") {
            if let Some(old) = self.dataset.take() {
                self.commit(old, line_no)?;
            }
            self.block = Block::Dataset;
            self.block_start = line_no;
            let step = self
                .pstep
                .or_else(|| fixed_usize(line, 58, 63))
                .unwrap_or(0);
            self.dataset = Some(Dataset {
                name: String::new(),
                step,
                time: fixed_f64(line, 12, 24).unwrap_or(0.0),
                records: Vec::new(),
                pending: None,
            });
            return Ok(());
        }

        if trimmed.starts_with("2C") {
            self.block = Block::Nodes;
            self.block_start = line_no;
            return Ok(());
        }

        if trimmed.starts_with("3C") {
            self.block = Block::Elements;
            self.block_start = line_no;
            return Ok(());
        }

        if trimmed.starts_with("-4") {
            let tokens = tokens(trimmed.trim_start_matches("-4"));
            if tokens.is_empty() {
                return Self::error(line_no, "empty -4 dataset header");
            }
            let Some(dataset) = self.dataset.as_mut() else {
                return Self::error(line_no, "-4 record outside a 100C dataset");
            };
            dataset.name = tokens[0].to_ascii_uppercase();
            dataset.records.clear();
            dataset.pending = None;
            return Ok(());
        }

        if trimmed.starts_with("-5") {
            // Component descriptions (and derived components such as `ALL`)
            // are not needed: the data records carry exactly the stored
            // values, and anything beyond the three displacements / one
            // temperature is ignored.
            if self.dataset.is_none() {
                return Self::error(line_no, "-5 record outside a 100C dataset");
            }
            return Ok(());
        }

        if trimmed.starts_with("-3") {
            match self.block {
                Block::Idle => {}
                Block::Dataset => {
                    if let Some(dataset) = self.dataset.take() {
                        self.commit(dataset, line_no)?;
                    }
                    self.block = Block::Idle;
                }
                Block::Nodes | Block::Elements => self.block = Block::Idle,
            }
            return Ok(());
        }

        if trimmed.starts_with("-1") {
            return match self.block {
                Block::Nodes => {
                    let tokens = tokens(trimmed.trim_start_matches("-1"));
                    if tokens.len() < 4 {
                        return Self::error(
                            line_no,
                            format!("node record has {} fields, expected 4", tokens.len()),
                        );
                    }
                    let id = tokens[0]
                        .parse::<i32>()
                        .map_err(|_| SubmodelError::FrdFormat {
                            line: line_no,
                            message: format!("invalid node id '{}'", tokens[0]),
                        })?;
                    let mut coords = [0.0; 3];
                    for (k, slot) in coords.iter_mut().enumerate() {
                        *slot =
                            tokens[k + 1]
                                .parse::<f64>()
                                .map_err(|_| SubmodelError::FrdFormat {
                                    line: line_no,
                                    message: format!(
                                        "invalid coordinate '{}' of node {id}",
                                        tokens[k + 1]
                                    ),
                                })?;
                    }
                    // The geometry itself comes from the caller's model; the
                    // 2C block is only validated here.
                    let _ = (id, coords);
                    Ok(())
                }
                Block::Elements => Ok(()),
                Block::Dataset => {
                    let Some(dataset) = self.dataset.as_mut() else {
                        return Self::error(line_no, "data record outside a dataset");
                    };
                    if let Some(pending) = dataset.pending.take() {
                        dataset.records.push(pending);
                    }
                    let tokens = tokens(trimmed.trim_start_matches("-1"));
                    if tokens.is_empty() {
                        return Self::error(line_no, "data record without a node id");
                    }
                    let id = tokens[0]
                        .parse::<i32>()
                        .map_err(|_| SubmodelError::FrdFormat {
                            line: line_no,
                            message: format!("invalid result node id '{}'", tokens[0]),
                        })?;
                    let mut values = Vec::with_capacity(tokens.len() - 1);
                    for token in &tokens[1..] {
                        values.push(token.parse::<f64>().map_err(|_| {
                            SubmodelError::FrdFormat {
                                line: line_no,
                                message: format!("invalid value '{token}' for node {id}"),
                            }
                        })?);
                    }
                    dataset.pending = Some((line_no, id, values));
                    Ok(())
                }
                Block::Idle => Self::error(line_no, "-1 record outside a block"),
            };
        }

        if trimmed.starts_with("-2") {
            return match self.block {
                Block::Dataset => {
                    let Some(dataset) = self.dataset.as_mut() else {
                        return Self::error(line_no, "-2 record outside a dataset");
                    };
                    let Some(pending) = dataset.pending.as_mut() else {
                        return Self::error(line_no, "-2 continuation without a -1 record");
                    };
                    for token in tokens(trimmed.trim_start_matches("-2")) {
                        pending.2.push(token.parse::<f64>().map_err(|_| {
                            SubmodelError::FrdFormat {
                                line: line_no,
                                message: format!("invalid continuation value '{token}'"),
                            }
                        })?);
                    }
                    Ok(())
                }
                Block::Elements => Ok(()),
                _ => Self::error(line_no, "-2 record outside a dataset"),
            };
        }

        // Unknown record: header lines (`1U`, `1P`, ...) and anything else
        // are ignored, like `../src/readfrd.c` does.
        Ok(())
    }

    fn close_open_block(&mut self, line_no: usize) -> Result<(), SubmodelError> {
        if let Some(dataset) = self.dataset.take() {
            self.commit(dataset, line_no)?;
        }
        self.block = Block::Idle;
        Ok(())
    }

    fn commit(&mut self, dataset: Dataset, line_no: usize) -> Result<(), SubmodelError> {
        let mut dataset = dataset;
        if let Some(pending) = dataset.pending.take() {
            dataset.records.push(pending);
        }
        if dataset.name.is_empty() {
            return Ok(());
        }
        if dataset.step != self.target {
            return Ok(());
        }
        let name = dataset.name.as_str();
        if name != "DISP" && name != "NDTEMP" {
            return Ok(());
        }
        if dataset.records.is_empty() {
            return Self::error(
                line_no,
                format!(
                    "{} dataset of step {} contains no records",
                    dataset.name, dataset.step
                ),
            );
        }
        let required = if name == "DISP" { 3 } else { 1 };
        let mut displacements = HashMap::new();
        let mut temperatures = HashMap::new();
        for (line, id, values) in &dataset.records {
            if values.len() < required {
                return Self::error(
                    *line,
                    format!(
                        "record of node {id} in dataset '{name}' has {} values, at least {required} are required",
                        values.len()
                    ),
                );
            }
            if name == "DISP" {
                displacements.insert(*id, [values[0], values[1], values[2]]);
            } else {
                temperatures.insert(*id, values[0]);
            }
        }
        if name == "DISP" {
            self.displacements = displacements;
        } else {
            self.temperatures = temperatures;
        }
        self.found = true;
        self.step = dataset.step;
        self.time = dataset.time;
        Ok(())
    }

    fn finish(self) -> Result<FrdField, SubmodelError> {
        if self.block != Block::Idle {
            return Err(SubmodelError::Truncated {
                line: self.block_start,
            });
        }
        if !self.found {
            return Err(SubmodelError::StepNotFound { step: self.target });
        }
        Ok(FrdField {
            step: self.step,
            time: self.time,
            displacements: self.displacements,
            temperatures: self.temperatures,
        })
    }
}

// ---------------------------------------------------------------------------
// Tolerant tokenizer
// ---------------------------------------------------------------------------

/// Split a fragment into numeric tokens.
///
/// Blanks separate tokens.  A sign also starts a new token when it follows a
/// completed number, which recovers the fixed-column output of CalculiX where
/// `-1.85714E-06` directly follows the node id (`... 2-1.85714E-06 ...`) or
/// the previous value.  Signs directly after `E`/`e` belong to the exponent.
fn tokens(fragment: &str) -> Vec<&str> {
    let bytes = fragment.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let c = bytes[i];
        if c.is_ascii_whitespace() || c == b'(' || c == b')' || c == b',' {
            i += 1;
            continue;
        }
        let start = i;
        let c = bytes[i];
        if !(c.is_ascii_digit() || c == b'.' || c == b'+' || c == b'-') {
            // A word token such as a dataset or component name.
            while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            out.push(&fragment[start..i]);
            continue;
        }
        if c == b'+' || c == b'-' {
            i += 1;
        }
        let mut seen_exponent = false;
        while i < bytes.len() {
            let c = bytes[i];
            if c.is_ascii_digit() || c == b'.' {
                i += 1;
                seen_exponent = false;
            } else if (c == b'E' || c == b'e') && !seen_exponent {
                i += 1;
                seen_exponent = true;
                if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                    i += 1;
                }
            } else {
                break;
            }
        }
        // Absorb a trailing letter suffix such as the `ALL` flag of
        // `1ALL` in a `-5` component line.
        while i < bytes.len() && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
            i += 1;
        }
        if i == start {
            i += 1;
            continue;
        }
        out.push(&fragment[start..i]);
    }
    out
}

#[cfg(test)]
fn leading_int(token: &str) -> Option<i32> {
    let digits: String = token
        .chars()
        .take_while(|c| c.is_ascii_digit() || *c == '-')
        .collect();
    digits.parse().ok()
}

fn fixed_usize(line: &str, start: usize, end: usize) -> Option<usize> {
    line.get(start..end)?.trim().parse().ok()
}

fn fixed_f64(line: &str, start: usize, end: usize) -> Option<f64> {
    line.get(start..end)?.trim().parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokenizer_handles_concatenated_values() {
        assert_eq!(
            tokens("         2-1.85714E-06 4.33333E-06 0.00000E+00"),
            ["2", "-1.85714E-06", "4.33333E-06", "0.00000E+00"]
        );
        assert_eq!(
            tokens(" 1.00000E+00-2.50000E-01 1.0E+02"),
            ["1.00000E+00", "-2.50000E-01", "1.0E+02"]
        );
        assert_eq!(tokens("DISP 4 1"), ["DISP", "4", "1"]);
        assert_eq!(
            tokens("ALL 1 2 0 0 1ALL"),
            ["ALL", "1", "2", "0", "0", "1ALL"]
        );
        assert_eq!(leading_int("1ALL"), Some(1));
    }
}
