//! Line lexing, field splitting and `*INCLUDE` expansion.
//!
//! CalculiX decks are line oriented. A line is either a comment (`**`), a
//! keyword (`*...`) or a data line. Data lines are split on commas when they
//! contain one, otherwise on whitespace (the parser also accepts tabs).
//! `*INCLUDE` files are spliced into the line stream, remembering the file
//! and line each line came from so error messages stay useful.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::ParseError;

/// Maximum nesting depth for `*INCLUDE`.
const MAX_INCLUDE_DEPTH: usize = 32;

/// One logical line of a deck after comment removal and include expansion.
#[derive(Debug, Clone)]
pub struct SourceLine {
    pub text: String,
    pub file: Option<Arc<str>>,
    /// 1-based line number inside `file`.
    pub line: usize,
}

/// A source location, cheap to clone and pass around.
#[derive(Debug, Clone)]
pub struct Loc {
    pub file: Option<Arc<str>>,
    pub line: usize,
}

impl Loc {
    pub fn new(file: Option<Arc<str>>, line: usize) -> Self {
        Self { file, line }
    }

    /// Build a [`ParseError`] pointing at this location.
    pub fn error(&self, message: impl Into<String>) -> ParseError {
        ParseError::new(self.file.as_deref().map(str::to_string), self.line, message)
    }
}

impl SourceLine {
    pub fn loc(&self) -> Loc {
        Loc::new(self.file.clone(), self.line)
    }
}

/// Split a data line into fields.
///
/// If the line contains a comma, fields are the comma separated pieces
/// (trimmed, empty pieces dropped). Otherwise the line is split on
/// arbitrary whitespace.
pub fn fields(line: &str) -> Vec<String> {
    let text = line.trim();
    if text.is_empty() {
        return Vec::new();
    }
    if text.contains(',') {
        text.split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .collect()
    } else {
        text.split_whitespace().map(str::to_string).collect()
    }
}

/// Split a data line into borrowed field slices, reusing caller storage.
///
/// This is the allocation-free variant of [`fields`] for the hot `*NODE` and
/// `*ELEMENT` readers.
pub fn fields_ref_into<'a>(line: &'a str, out: &mut Vec<&'a str>) {
    out.clear();
    let text = line.trim();
    if text.is_empty() {
        return;
    }
    if text.contains(',') {
        out.extend(
            text.split(',')
                .map(str::trim)
                .filter(|field| !field.is_empty()),
        );
    } else {
        out.extend(text.split_whitespace());
    }
}

/// Split a data line into fields **keeping empty fields**.
///
/// CalculiX reads its data lines positionally (`splitline` fills
/// `textpart(1..n)` with the comma separated pieces, blanks included), so a
/// line such as `7443, 2, , -5e-07` has a dof range in field 2 and the value
/// in field 4.  Use this variant wherever a blank field is meaningful
/// (`*BOUNDARY`, `*DLOAD`, ...); [`fields`] remains the right choice for
/// cards that list tokens (node/element ids).
pub fn fields_keep_empty(line: &str) -> Vec<String> {
    let text = line.trim();
    if text.is_empty() {
        return Vec::new();
    }
    if text.contains(',') {
        let mut fields: Vec<String> = text
            .split(',')
            .map(|field| field.trim().to_string())
            .collect();
        // `../src/splitline.f` drops a trailing empty field (`if(j.eq.0)
        // n=n-1`): `a,b,` has two fields, `a,,b` keeps the blank.
        if fields.last().is_some_and(String::is_empty) {
            fields.pop();
        }
        fields
    } else {
        text.split_whitespace().map(str::to_string).collect()
    }
}

/// Normalise a keyword or parameter name: upper case, no whitespace.
pub fn normalize_name(name: &str) -> String {
    name.chars()
        .filter(|c| !c.is_whitespace())
        .collect::<String>()
        .to_ascii_uppercase()
}

/// Parse a floating point number, also accepting Fortran `D` exponents.
pub fn parse_f64(token: &str) -> Option<f64> {
    let t = token.trim();
    if let Ok(v) = t.parse::<f64>() {
        return Some(v);
    }
    // Fortran style exponents: 1.0D-3, 2d+0 ...
    if t.contains('D') || t.contains('d') {
        let fixed = t.replace(['D', 'd'], "E");
        return fixed.parse::<f64>().ok();
    }
    None
}

/// Read and expand a file, resolving `*INCLUDE` relative to its directory.
pub fn expand_file(path: &Path) -> Result<Vec<SourceLine>, ParseError> {
    read_file_recursive(path, 0)
}

/// Expand an in-memory source. `base_dir` is required when the text contains
/// an `*INCLUDE` keyword.
pub fn expand_source(
    src: &str,
    name: Option<&str>,
    base_dir: Option<&Path>,
) -> Result<Vec<SourceLine>, ParseError> {
    let file: Option<Arc<str>> = name.map(Arc::from);
    expand_text(src, file, base_dir, 0)
}

fn read_file_recursive(path: &Path, depth: usize) -> Result<Vec<SourceLine>, ParseError> {
    let src = std::fs::read_to_string(path).map_err(|e| {
        ParseError::new(
            Some(path.display().to_string()),
            1,
            format!("cannot read input file: {e}"),
        )
    })?;
    let base = path.parent().map(Path::to_path_buf);
    let file: Arc<str> = Arc::from(path.display().to_string());
    expand_text(&src, Some(file), base.as_deref(), depth)
}

fn expand_text(
    src: &str,
    file: Option<Arc<str>>,
    base_dir: Option<&Path>,
    depth: usize,
) -> Result<Vec<SourceLine>, ParseError> {
    let mut out = Vec::new();
    for (idx, raw) in src.lines().enumerate() {
        let line_no = idx + 1;
        let text = raw.strip_suffix('\r').unwrap_or(raw);
        let trimmed = text.trim();
        if trimmed.is_empty() || trimmed.starts_with("**") {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('*')
            && keyword_is_include(rest)
        {
            let loc = Loc::new(file.clone(), line_no);
            let input =
                include_input(rest).ok_or_else(|| loc.error("*INCLUDE requires INPUT=<file>"))?;
            let Some(base) = base_dir else {
                return Err(loc.error(
                    "*INCLUDE cannot be resolved without a base directory (use parse_file or parse_str with base_dir)",
                ));
            };
            if depth >= MAX_INCLUDE_DEPTH {
                return Err(loc.error(format!(
                    "*INCLUDE nesting exceeds the maximum depth of {MAX_INCLUDE_DEPTH}"
                )));
            }
            let path = PathBuf::from(&input);
            let path = if path.is_absolute() {
                path
            } else {
                base.join(path)
            };
            let mut included = read_file_recursive(&path, depth + 1)?;
            out.append(&mut included);
            continue;
        }
        out.push(SourceLine {
            text: text.to_string(),
            file: file.clone(),
            line: line_no,
        });
    }
    Ok(out)
}

/// `rest` is the keyword line without the leading `*`.
fn keyword_is_include(rest: &str) -> bool {
    let name = rest.split(',').next().unwrap_or("");
    normalize_name(name) == "INCLUDE"
}

/// Extract the `INPUT=` parameter of an `*INCLUDE` line (quotes removed).
fn include_input(rest: &str) -> Option<String> {
    let (_, params) = rest.split_once(',')?;
    params.split(',').find_map(|field| {
        let (key, value) = field.split_once('=')?;
        (normalize_name(key) == "INPUT").then(|| {
            value
                .trim()
                .trim_matches(|c| c == '"' || c == '\'')
                .trim()
                .to_string()
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splits_on_commas_when_present() {
        assert_eq!(fields(" 1, 2 ,3 "), ["1", "2", "3"]);
        assert_eq!(fields("U,RF"), ["U", "RF"]);
    }

    #[test]
    fn splits_on_whitespace_without_commas() {
        assert_eq!(fields("1  -2.0\t3"), ["1", "-2.0", "3"]);
    }

    #[test]
    fn keep_empty_preserves_fortran_positions() {
        assert_eq!(
            fields_keep_empty("7443, 2, , -5e-07"),
            ["7443", "2", "", "-5e-07"]
        );
        assert_eq!(fields_keep_empty(" 1, 2 ,3 "), ["1", "2", "3"]);
        // A trailing comma is not a field, like `splitline.f`.
        assert_eq!(fields_keep_empty("a,b,"), ["a", "b"]);
        assert_eq!(fields_keep_empty("a,,b"), ["a", "", "b"]);
        assert_eq!(fields_keep_empty(""), Vec::<String>::new());
        // Without commas the whitespace split cannot represent blanks.
        assert_eq!(fields_keep_empty("1  -2.0"), ["1", "-2.0"]);
    }

    #[test]
    fn accepts_fortran_exponents() {
        assert_eq!(parse_f64("1.0D-3"), Some(1.0e-3));
        assert_eq!(parse_f64(".5"), Some(0.5));
        assert_eq!(parse_f64("abc"), None);
    }

    #[test]
    fn include_input_is_parsed() {
        assert_eq!(
            include_input(", INPUT='mesh/inner.inp'").as_deref(),
            Some("mesh/inner.inp")
        );
        assert_eq!(include_input(", INPUT = a.inp").as_deref(), Some("a.inp"));
        assert_eq!(include_input(""), None);
    }
}
