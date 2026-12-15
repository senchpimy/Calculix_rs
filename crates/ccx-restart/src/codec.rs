//! Low-level text codec used by the restart format.
//!
//! The format is line based.  Every line is a record whose fields are
//! separated by a single TAB.  Strings are escaped so that a field never
//! contains a TAB or a newline:
//!
//! | character | escape |
//! |-----------|--------|
//! | `\`       | `\\`   |
//! | space     | `\s`   |
//! | tab       | `\t`   |
//! | newline   | `\n`   |
//! | CR        | `\r`   |
//!
//! Spaces are escaped as well (and not just tabs) so that a record stays a
//! single shell-like token sequence even if a tool normalises tabs to spaces.
//!
//! Floating point values are written with [`format!("{value:e}")`], the
//! shortest representation that round-trips bit-exactly through
//! [`str::parse::<f64>`] for every finite value (including `-0.0` and
//! subnormals).  `NaN` is written as `NaN`; its payload/sign bits are not
//! preserved (documented limitation, restart state never carries NaN).
//!
//! Writers and readers are deliberately explicit (no serde/bincode): every
//! record layout is spelled out next to its counterpart in the `model`
//! module.

use std::fmt;
use std::path::Path;

use crate::RestartError;

/// Error while decoding one section payload.
#[derive(Debug)]
pub(crate) enum DecodeError {
    /// The payload is syntactically invalid (wrong tag, bad number, ...).
    Format(String),
    /// The payload uses a tag this build does not understand.
    Unsupported(String),
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DecodeError::Format(message) => write!(f, "{message}"),
            DecodeError::Unsupported(message) => write!(f, "{message}"),
        }
    }
}

impl DecodeError {
    pub(crate) fn into_restart(self, path: &Path, section: &str) -> RestartError {
        match self {
            DecodeError::Format(message) => RestartError::Format {
                path: path.to_path_buf(),
                context: format!("section '{section}'"),
                message,
            },
            DecodeError::Unsupported(message) => RestartError::Unsupported {
                path: path.to_path_buf(),
                what: format!("section '{section}': {message}"),
            },
        }
    }
}

/// Format a float for the restart file.
///
/// `LowerExp` is short and round-trips bit-exactly for finite values; `-0.0`
/// becomes `-0e0`, which parses back to negative zero.
pub(crate) fn format_f64(value: f64) -> String {
    if value.is_nan() {
        "NaN".to_string()
    } else {
        format!("{value:e}")
    }
}

/// Escape a string so it contains neither TAB nor newline.
pub(crate) fn escape(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            ' ' => out.push_str("\\s"),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            _ => out.push(c),
        }
    }
    out
}

/// Reverse of [`escape`].
pub(crate) fn unescape(value: &str) -> Result<String, DecodeError> {
    let mut out = String::with_capacity(value.len());
    let mut chars = value.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('\\') => out.push('\\'),
            Some('s') => out.push(' '),
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('r') => out.push('\r'),
            Some(other) => {
                return Err(DecodeError::Format(format!(
                    "unknown escape sequence '\\{other}' in string"
                )));
            }
            None => {
                return Err(DecodeError::Format(
                    "string ends with a lone backslash".to_string(),
                ));
            }
        }
    }
    Ok(out)
}

/// Builder of one section payload.
#[derive(Default)]
pub(crate) struct Out {
    pub(crate) text: String,
}

impl Out {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// Append a raw tag/field (no escaping; tags are ASCII identifiers).
    pub(crate) fn tag(&mut self, value: &str) {
        self.text.push_str(value);
        self.text.push('\t');
    }

    /// Append an escaped string field.
    pub(crate) fn string(&mut self, value: &str) {
        self.text.push_str(&escape(value));
        self.text.push('\t');
    }

    pub(crate) fn f64(&mut self, value: f64) {
        self.text.push_str(&format_f64(value));
        self.text.push('\t');
    }

    pub(crate) fn usize(&mut self, value: usize) {
        self.text.push_str(&value.to_string());
        self.text.push('\t');
    }

    pub(crate) fn i32(&mut self, value: i32) {
        self.text.push_str(&value.to_string());
        self.text.push('\t');
    }

    pub(crate) fn bool(&mut self, value: bool) {
        self.tag(if value { "1" } else { "0" });
    }

    /// `0` for `None`, `1` followed by the value for `Some`.
    pub(crate) fn opt_f64(&mut self, value: Option<f64>) {
        match value {
            Some(v) => {
                self.bool(true);
                self.f64(v);
            }
            None => self.bool(false),
        }
    }

    pub(crate) fn opt_usize(&mut self, value: Option<usize>) {
        match value {
            Some(v) => {
                self.bool(true);
                self.usize(v);
            }
            None => self.bool(false),
        }
    }

    pub(crate) fn opt_bool(&mut self, value: Option<bool>) {
        match value {
            Some(v) => {
                self.bool(true);
                self.bool(v);
            }
            None => self.bool(false),
        }
    }

    pub(crate) fn opt_string(&mut self, value: Option<&str>) {
        match value {
            Some(v) => {
                self.bool(true);
                self.string(v);
            }
            None => self.bool(false),
        }
    }

    pub(crate) fn f64s<const N: usize>(&mut self, values: &[f64; N]) {
        for &v in values {
            self.f64(v);
        }
    }

    pub(crate) fn usizes(&mut self, values: &[usize]) {
        self.usize(values.len());
        for &v in values {
            self.usize(v);
        }
    }

    pub(crate) fn end(&mut self) {
        self.text.push('\n');
    }
}

/// One decoded record.
pub(crate) struct Fields<'a> {
    parts: std::str::Split<'a, char>,
    line: usize,
    used: usize,
}

impl<'a> Fields<'a> {
    fn new(line: &'a str, line_no: usize) -> Self {
        Self {
            parts: line.split('\t'),
            line: line_no,
            used: 0,
        }
    }

    fn next_raw(&mut self) -> Result<&'a str, DecodeError> {
        let value = self.parts.next().ok_or_else(|| {
            DecodeError::Format(format!(
                "line {}: expected field {}, record ended early",
                self.line,
                self.used + 1
            ))
        })?;
        self.used += 1;
        Ok(value)
    }

    /// Read a raw tag (no unescaping).
    pub(crate) fn tag(&mut self) -> Result<&'a str, DecodeError> {
        self.next_raw()
    }

    pub(crate) fn expect_tag(&mut self, expected: &str) -> Result<(), DecodeError> {
        let found = self.tag()?;
        if found == expected {
            Ok(())
        } else {
            Err(DecodeError::Unsupported(format!(
                "line {}: expected tag '{expected}', found '{found}'",
                self.line
            )))
        }
    }

    pub(crate) fn string(&mut self) -> Result<String, DecodeError> {
        unescape(self.next_raw()?)
    }

    pub(crate) fn f64(&mut self) -> Result<f64, DecodeError> {
        let raw = self.next_raw()?;
        raw.parse::<f64>().map_err(|_| {
            DecodeError::Format(format!(
                "line {}: field {} is not a valid number: '{raw}'",
                self.line, self.used
            ))
        })
    }

    pub(crate) fn usize(&mut self) -> Result<usize, DecodeError> {
        let raw = self.next_raw()?;
        raw.parse::<usize>().map_err(|_| {
            DecodeError::Format(format!(
                "line {}: field {} is not a valid unsigned integer: '{raw}'",
                self.line, self.used
            ))
        })
    }

    pub(crate) fn i32(&mut self) -> Result<i32, DecodeError> {
        let raw = self.next_raw()?;
        raw.parse::<i32>().map_err(|_| {
            DecodeError::Format(format!(
                "line {}: field {} is not a valid 32-bit integer: '{raw}'",
                self.line, self.used
            ))
        })
    }

    pub(crate) fn bool(&mut self) -> Result<bool, DecodeError> {
        match self.next_raw()? {
            "0" => Ok(false),
            "1" => Ok(true),
            other => Err(DecodeError::Format(format!(
                "line {}: expected boolean 0/1, found '{other}'",
                self.line
            ))),
        }
    }

    pub(crate) fn opt_f64(&mut self) -> Result<Option<f64>, DecodeError> {
        if self.bool()? {
            Ok(Some(self.f64()?))
        } else {
            Ok(None)
        }
    }

    pub(crate) fn opt_usize(&mut self) -> Result<Option<usize>, DecodeError> {
        if self.bool()? {
            Ok(Some(self.usize()?))
        } else {
            Ok(None)
        }
    }

    pub(crate) fn opt_bool(&mut self) -> Result<Option<bool>, DecodeError> {
        if self.bool()? {
            Ok(Some(self.bool()?))
        } else {
            Ok(None)
        }
    }

    pub(crate) fn opt_string(&mut self) -> Result<Option<String>, DecodeError> {
        if self.bool()? {
            Ok(Some(self.string()?))
        } else {
            Ok(None)
        }
    }

    pub(crate) fn f64s3(&mut self) -> Result<[f64; 3], DecodeError> {
        Ok([self.f64()?, self.f64()?, self.f64()?])
    }

    pub(crate) fn f64s6(&mut self) -> Result<[f64; 6], DecodeError> {
        Ok([
            self.f64()?,
            self.f64()?,
            self.f64()?,
            self.f64()?,
            self.f64()?,
            self.f64()?,
        ])
    }

    pub(crate) fn usizes(&mut self) -> Result<Vec<usize>, DecodeError> {
        let count = self.usize()?;
        // Guard against absurd counts in a corrupted (but checksum-valid)
        // payload: each entry needs at least two bytes in the file, but the
        // reader works on an already bounded payload, so cap by remaining
        // fields to avoid a huge allocation.
        let remaining = self.parts.clone().count();
        if count > remaining {
            return Err(DecodeError::Format(format!(
                "line {}: list claims {count} entries but only {remaining} fields remain",
                self.line
            )));
        }
        let mut out = Vec::with_capacity(count);
        for _ in 0..count {
            out.push(self.usize()?);
        }
        Ok(out)
    }
}

/// Record-oriented view of one section payload.
pub(crate) struct Reader<'a> {
    lines: std::str::Lines<'a>,
    line_no: usize,
}

impl<'a> Reader<'a> {
    pub(crate) fn new(payload: &'a str) -> Self {
        Self {
            lines: payload.lines(),
            line_no: 0,
        }
    }

    pub(crate) fn next(&mut self) -> Result<Fields<'a>, DecodeError> {
        let line = self.lines.next().ok_or_else(|| {
            DecodeError::Format(format!(
                "line {}: unexpected end of section (missing record)",
                self.line_no + 1
            ))
        })?;
        self.line_no += 1;
        Ok(Fields::new(line, self.line_no))
    }

    /// Read the next record, or `None` at the end of the section.
    ///
    /// Used for optional trailing records added after a format version was
    /// released (older files simply end before them).
    pub(crate) fn next_optional(&mut self) -> Result<Option<Fields<'a>>, DecodeError> {
        match self.lines.next() {
            Some(line) => {
                self.line_no += 1;
                Ok(Some(Fields::new(line, self.line_no)))
            }
            None => Ok(None),
        }
    }

    /// Require that the payload has no further records.
    pub(crate) fn finish(mut self) -> Result<(), DecodeError> {
        if let Some(line) = self.lines.next() {
            return Err(DecodeError::Format(format!(
                "line {}: unexpected trailing record: '{line}'",
                self.line_no + 1
            )));
        }
        Ok(())
    }
}

/// CRC-32 (IEEE 802.3, reflected polynomial `0xEDB88320`).
///
/// Implemented locally to keep the crate dependency-free (no `crc32fast`).
pub(crate) fn crc32(data: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFFu32;
    for &byte in data {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = if crc & 1 != 0 {
                (crc >> 1) ^ 0xEDB8_8320
            } else {
                crc >> 1
            };
        }
    }
    !crc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn string_escapes_round_trip() {
        for s in [
            "",
            "plain",
            "with space",
            "tab\there",
            "line\nbreak",
            "back\\slash",
            "cr\rhere",
            "ñandú ✓",
        ] {
            assert_eq!(unescape(&escape(s)).unwrap(), s);
        }
    }

    #[test]
    fn floats_round_trip_bit_exactly() {
        for v in [
            0.0f64,
            -0.0,
            1.0,
            -2.5e-17,
            1.0 / 3.0,
            f64::MIN_POSITIVE,
            5e-324,
            1e300,
            1e-300,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let text = format_f64(v);
            let back: f64 = text.parse().unwrap();
            assert_eq!(back.to_bits(), v.to_bits(), "value {v:?} via {text}");
        }
    }

    #[test]
    fn crc32_matches_known_vector() {
        // IEEE 802.3 check value for "123456789".
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
        assert_eq!(crc32(b""), 0);
    }
}
