//! Restart file handling for the CalculiX Rust port.
//!
//! # Purpose
//!
//! A restart file stores everything needed to continue a solved job: the
//! [`ccx_model::Model`] (mesh, sets, materials, sections, steps, loads, ...)
//! plus the [`ccx_model::StepResult`] history, the next step number and the
//! total time.  In CalculiX this information is written by
//! `src/restartwrite.f` into the *unformatted* Fortran file `jobname.rout` and
//! read back by `src/restartread.f` from `jobname.rin` (see
//! `doc/CalculiX.tex` §*RESTART).  This crate provides the same capability
//! with a **self-describing, deterministic text format** instead of an
//! unformatted Fortran stream, so that a restart survives compiler/word-size
//! changes and can be inspected with any text tool.
//!
//! # File layout
//!
//! ```text
//! CALCULIX-RESTART<TAB>3<TAB><count>\n
//! section<TAB>meta<TAB><len><TAB><crc32 hex>\n
//! <len bytes of payload>
//! section<TAB>heading<TAB>...
//! ...
//! ```
//!
//! * The first line is the magic string and the format version
//!   ([`FORMAT_VERSION`]) followed by the number of sections.
//! * Each section starts with a header line holding the section name, the
//!   exact payload length in bytes and the CRC-32 (IEEE 802.3) of those bytes.
//!   The payload follows immediately and always ends with a newline.
//! * Payloads are records of TAB separated fields (`codec` module); strings
//!   are escaped so a field never contains a TAB or newline.
//! * Sections appear in a fixed order, values are written with the shortest
//!   round-tripping float representation, and maps are serialised through
//!   their sorted [`std::collections::BTreeMap`] representation.  Writing the
//!   same [`RestartFile`] twice therefore yields **byte-identical** files.
//!
//! The checksum/length framing lets [`read_restart`] detect truncation and
//! corruption per section instead of silently producing a partial model, and
//! the version check rejects files written by an incompatible build.
//!
//! # Stored / omitted model fields
//!
//! All [`Model`] and [`StepResult`] fields are stored except
//! `node_map`/`element_map`, which are derived indices rebuilt on read.  See
//! the `model` module for the exact record layout and the rationale.
//!
//! # Format versions
//!
//! * **v3** (current): adds the wave-11 records — rate-dependent plasticity
//!   (`*RATE DEPENDENT`), damage initiation/evolution, `*VISCO` options, the
//!   full `*COUPLED TEMPERATURE-DISPLACEMENT` option set, `*GAP` and
//!   `*GAP HEAT GENERATION` definitions, and the `TYPE=DISPLACEMENT`,
//!   `PRESSURE`, `TOTAL PRESSURE`, `MASSFLOW`, `TURBULENCE`, `SOLUTION` and
//!   `STRESS, USER` initial conditions.
//! * **v2**: the previous layout.  It is still **readable**: the fields it
//!   did not know decode to their `Default` value and the step `buckle` alias
//!   is taken from `buckling`.  Writing always emits v3, so reading a v2 file
//!   and writing it back upgrades it.
//! * **v1**: the oldest readable layout.  It lacks all wave-5 records; they
//!   decode to defaults.
//!
//! # Known limitations
//!
//! * `NaN` values are written as `NaN`; the sign/payload bits of a NaN are
//!   not preserved (restart state is expected to be finite).  `±inf` and
//!   `-0.0` round-trip exactly.
//! * Element types/strings are restored verbatim, including
//!   [`ccx_model::ElementType::Unsupported`].
//! * The format is the port's own; it is **not** binary compatible with
//!   CalculiX `.rout`/`.rin` files.

#![forbid(unsafe_code)]

mod codec;
mod model;

use std::collections::BTreeMap;
use std::io;
use std::path::{Path, PathBuf};

use ccx_model::{Model, StepResult};

/// Version of the restart text format written by this crate.
///
/// Increment whenever a record layout changes incompatibly.
pub const FORMAT_VERSION: u32 = 3;

/// Oldest format version this build can still read.
///
/// v1 files lack the wave-5 records and v2 files lack the wave-11 records;
/// they decode to defaults (see the module documentation).
pub const MIN_FORMAT_VERSION: u32 = 1;

const MAGIC: &str = "CALCULIX-RESTART";

/// Sections written by [`write_restart`], in file order.
///
/// `meta` and `results` are produced by this module, the rest by
/// `model::encode_model`.
const SECTION_NAMES: &[&str] = &[
    "meta",
    "heading",
    "nodes",
    "elements",
    "node_sets",
    "element_sets",
    "materials",
    "sections",
    "orientations",
    "distributions",
    "surfaces",
    "initial",
    "initial_gradient",
    "initial_extra",
    "gaps",
    "gap_heat_generation",
    "steps",
    "amplitudes",
    "contact",
    "surface_behavior",
    "ties",
    "adjust",
    "distributing_couplings",
    "pretension",
    "changes",
    "mpcs",
    "transform_f",
    "misc",
    "restart_read",
    "results",
];

/// Error produced while reading or writing a restart file.
#[derive(Debug, thiserror::Error)]
pub enum RestartError {
    /// The file could not be opened/read/written.
    #[error("I/O error on restart file '{}': {source}", path.display())]
    Io {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    /// The file does not follow the restart text layout.
    #[error("malformed restart file '{}' ({context}): {message}", path.display())]
    Format {
        path: PathBuf,
        context: String,
        message: String,
    },
    /// The file was produced by a different [`FORMAT_VERSION`].
    #[error(
        "restart file has format version {found}, but this build reads versions {minimum} through {expected}"
    )]
    Version {
        found: u32,
        expected: u32,
        minimum: u32,
    },
    /// The file ends in the middle of a line/section.
    #[error("truncated restart file '{}': {message}", path.display())]
    Truncated { path: PathBuf, message: String },
    /// A section payload does not match the checksum stored in its header.
    #[error(
        "checksum mismatch in section '{section}' of '{}': expected {expected:#010x}, computed {found:#010x}",
        path.display()
    )]
    Checksum {
        path: PathBuf,
        section: String,
        expected: u32,
        found: u32,
    },
    /// The file uses a record/tag this build does not understand.
    #[error("unsupported restart data in '{}': {what}", path.display())]
    Unsupported { path: PathBuf, what: String },
}

/// Complete state needed to continue a calculation.
#[derive(Debug, Clone, PartialEq)]
pub struct RestartFile {
    /// Format version (always [`FORMAT_VERSION`] for files written here).
    pub version: u32,
    /// Input model, including mesh, materials, sections and step definitions.
    pub model: Model,
    /// Results of the stored increments, in order.
    pub results: Vec<StepResult>,
    /// Number of the next step to solve (0-based index into `model.steps`).
    pub next_step: usize,
    /// Total time at the end of the stored history.
    pub time: f64,
}

/// Return the pair of restart file names for a job base name.
///
/// The first element is the file written by [`write_restart`] (the port's
/// analogue of CalculiX `jobname.rout`), the second the file a subsequent job
/// reads (the analogue of `jobname.rin`).  As in the CalculiX manual, a
/// continued job copies/renames the state written by the previous run to the
/// new job's read name; both names are returned so callers do not hard-code
/// the extensions.
///
/// Existing extensions are replaced: `dir/job.inp` yields
/// `("dir/job.rsta", "dir/job.rstr")`.
pub fn restart_paths(job_base: &Path) -> (PathBuf, PathBuf) {
    (
        job_base.with_extension("rsta"),
        job_base.with_extension("rstr"),
    )
}

/// Write `state` to `path` (creating/overwriting the file).
///
/// The output is deterministic: no timestamps, no hash-map iteration order.
pub fn write_restart(path: &Path, state: &RestartFile) -> Result<(), RestartError> {
    // Older versions are accepted and written as the current format, so a
    // restart read from a v1 file can be continued and re-written.  A state
    // claiming a *newer* version is refused: this build cannot represent it.
    if !(MIN_FORMAT_VERSION..=FORMAT_VERSION).contains(&state.version) {
        return Err(RestartError::Version {
            found: state.version,
            expected: FORMAT_VERSION,
            minimum: MIN_FORMAT_VERSION,
        });
    }

    let mut sections: Vec<(&str, String)> = Vec::with_capacity(SECTION_NAMES.len());
    sections.push(("meta", encode_meta(state)));
    sections.extend(model::encode_model(&state.model));
    sections.push(("results", model::encode_results(&state.results)));

    let mut text = String::new();
    text.push_str(MAGIC);
    text.push('\t');
    text.push_str(&FORMAT_VERSION.to_string());
    text.push('\t');
    text.push_str(&sections.len().to_string());
    text.push('\n');
    for (name, payload) in &sections {
        let checksum = codec::crc32(payload.as_bytes());
        text.push_str("section\t");
        text.push_str(name);
        text.push('\t');
        text.push_str(&payload.len().to_string());
        text.push('\t');
        text.push_str(&format!("{checksum:08x}"));
        text.push('\n');
        text.push_str(payload);
    }

    std::fs::write(path, text.as_bytes()).map_err(|source| RestartError::Io {
        path: path.to_path_buf(),
        source,
    })
}

/// Read a restart file written by [`write_restart`].
///
/// Every failure mode returns a [`RestartError`]; the function never panics on
/// malformed input.
pub fn read_restart(path: &Path) -> Result<RestartFile, RestartError> {
    let data = std::fs::read(path).map_err(|source| RestartError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let mut cursor = Cursor::new(&data, path);

    // --- file header ------------------------------------------------------
    let header = cursor.read_line("file header")?;
    let mut fields = header.split('\t');
    let magic = fields.next().unwrap_or_default();
    if magic != MAGIC {
        return Err(RestartError::Format {
            path: path.to_path_buf(),
            context: "file header".to_string(),
            message: format!("expected magic '{MAGIC}', found '{magic}'"),
        });
    }
    let version = parse_u32(fields.next(), path, "format version")?;
    if !(MIN_FORMAT_VERSION..=FORMAT_VERSION).contains(&version) {
        return Err(RestartError::Version {
            found: version,
            expected: FORMAT_VERSION,
            minimum: MIN_FORMAT_VERSION,
        });
    }
    let section_count = parse_usize(fields.next(), path, "section count")?;
    if fields.next().is_some() {
        return Err(RestartError::Format {
            path: path.to_path_buf(),
            context: "file header".to_string(),
            message: "trailing fields after the section count".to_string(),
        });
    }

    // --- sections ---------------------------------------------------------
    let mut sections: BTreeMap<String, String> = BTreeMap::new();
    for index in 0..section_count {
        let context = format!("section header #{index}");
        let header = cursor.read_line(&context)?;
        let mut fields = header.split('\t');
        let tag = fields.next().unwrap_or_default();
        if tag != "section" {
            return Err(RestartError::Format {
                path: path.to_path_buf(),
                context,
                message: format!("expected 'section', found '{tag}'"),
            });
        }
        let name = fields
            .next()
            .ok_or_else(|| RestartError::Format {
                path: path.to_path_buf(),
                context: format!("section header #{index}"),
                message: "missing section name".to_string(),
            })?
            .to_string();
        if !SECTION_NAMES.contains(&name.as_str()) {
            return Err(RestartError::Unsupported {
                path: path.to_path_buf(),
                what: format!("unknown section '{name}'"),
            });
        }
        let length = parse_usize(fields.next(), path, "section length")?;
        let checksum_field = fields.next().ok_or_else(|| RestartError::Format {
            path: path.to_path_buf(),
            context: format!("section header for '{name}'"),
            message: "missing checksum".to_string(),
        })?;
        let expected =
            u32::from_str_radix(checksum_field, 16).map_err(|_| RestartError::Format {
                path: path.to_path_buf(),
                context: format!("section header for '{name}'"),
                message: format!("invalid CRC-32 '{checksum_field}'"),
            })?;
        if fields.next().is_some() {
            return Err(RestartError::Format {
                path: path.to_path_buf(),
                context: format!("section header for '{name}'"),
                message: "trailing fields after the checksum".to_string(),
            });
        }

        let payload_bytes = cursor.read_exact(length, &format!("payload of section '{name}'"))?;
        let found = codec::crc32(payload_bytes);
        if found != expected {
            return Err(RestartError::Checksum {
                path: path.to_path_buf(),
                section: name,
                expected,
                found,
            });
        }
        let payload = std::str::from_utf8(payload_bytes).map_err(|error| RestartError::Format {
            path: path.to_path_buf(),
            context: format!("payload of section '{name}'"),
            message: format!("not valid UTF-8: {error}"),
        })?;
        if sections.insert(name.clone(), payload.to_string()).is_some() {
            return Err(RestartError::Format {
                path: path.to_path_buf(),
                context: "section table".to_string(),
                message: format!("duplicate section '{name}'"),
            });
        }
    }
    if !cursor.is_empty() {
        return Err(RestartError::Format {
            path: path.to_path_buf(),
            context: "section table".to_string(),
            message: format!(
                "{} unexpected trailing byte(s) after {section_count} sections",
                cursor.remaining()
            ),
        });
    }

    // --- assemble ---------------------------------------------------------
    let meta_payload = take_section(&mut sections, "meta", path)?;
    let (next_step, time) = decode_meta(path, &meta_payload)?;
    let model = model::decode_model(path, version, &mut |name| {
        take_section(&mut sections, name, path)
    })?;
    let results_payload = take_section(&mut sections, "results", path)?;
    let results = model::decode_results(path, version, &results_payload)?;

    if let Some((name, _)) = sections.iter().next() {
        return Err(RestartError::Format {
            path: path.to_path_buf(),
            context: "section table".to_string(),
            message: format!("section '{name}' was not consumed"),
        });
    }

    Ok(RestartFile {
        version,
        model,
        results,
        next_step,
        time,
    })
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

fn encode_meta(state: &RestartFile) -> String {
    let mut out = codec::Out::new();
    out.tag("meta");
    out.usize(state.next_step);
    out.f64(state.time);
    out.end();
    out.text
}

fn decode_meta(path: &Path, payload: &str) -> Result<(usize, f64), RestartError> {
    let mut reader = codec::Reader::new(payload);
    let result: Result<(usize, f64), codec::DecodeError> = (|| {
        let mut fields = reader.next()?;
        fields.expect_tag("meta")?;
        Ok((fields.usize()?, fields.f64()?))
    })();
    let value = result.map_err(|e| e.into_restart(path, "meta"))?;
    reader.finish().map_err(|e| e.into_restart(path, "meta"))?;
    Ok(value)
}

fn take_section(
    sections: &mut BTreeMap<String, String>,
    name: &str,
    path: &Path,
) -> Result<String, RestartError> {
    sections
        .remove(name)
        .ok_or_else(|| RestartError::Truncated {
            path: path.to_path_buf(),
            message: format!("missing section '{name}'"),
        })
}

fn parse_u32(value: Option<&str>, path: &Path, what: &str) -> Result<u32, RestartError> {
    let value = value.ok_or_else(|| RestartError::Format {
        path: path.to_path_buf(),
        context: "file header".to_string(),
        message: format!("missing {what}"),
    })?;
    value.parse::<u32>().map_err(|_| RestartError::Format {
        path: path.to_path_buf(),
        context: "file header".to_string(),
        message: format!("{what} is not a 32-bit unsigned integer: '{value}'"),
    })
}

fn parse_usize(value: Option<&str>, path: &Path, what: &str) -> Result<usize, RestartError> {
    let value = value.ok_or_else(|| RestartError::Format {
        path: path.to_path_buf(),
        context: "section header".to_string(),
        message: format!("missing {what}"),
    })?;
    value.parse::<usize>().map_err(|_| RestartError::Format {
        path: path.to_path_buf(),
        context: "section header".to_string(),
        message: format!("{what} is not an unsigned integer: '{value}'"),
    })
}

/// Byte cursor over a restart file, tracking byte offsets for diagnostics.
struct Cursor<'a> {
    data: &'a [u8],
    pos: usize,
    path: &'a Path,
}

impl<'a> Cursor<'a> {
    fn new(data: &'a [u8], path: &'a Path) -> Self {
        Self { data, pos: 0, path }
    }

    fn remaining(&self) -> usize {
        self.data.len() - self.pos
    }

    fn is_empty(&self) -> bool {
        self.pos >= self.data.len()
    }

    fn read_line(&mut self, context: &str) -> Result<&'a str, RestartError> {
        let rest = &self.data[self.pos..];
        let end = rest
            .iter()
            .position(|&b| b == b'\n')
            .ok_or_else(|| RestartError::Truncated {
                path: self.path.to_path_buf(),
                message: format!("unterminated {context} at byte {}", self.pos),
            })?;
        let line = &rest[..end];
        self.pos += end + 1;
        std::str::from_utf8(line).map_err(|error| RestartError::Format {
            path: self.path.to_path_buf(),
            context: context.to_string(),
            message: format!("not valid UTF-8: {error}"),
        })
    }

    fn read_exact(&mut self, length: usize, context: &str) -> Result<&'a [u8], RestartError> {
        if self.remaining() < length {
            return Err(RestartError::Truncated {
                path: self.path.to_path_buf(),
                message: format!(
                    "{context} needs {length} byte(s), only {} remain",
                    self.remaining()
                ),
            });
        }
        let bytes = &self.data[self.pos..self.pos + length];
        self.pos += length;
        Ok(bytes)
    }
}
