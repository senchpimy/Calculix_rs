//! Parse error type for the INP reader.

/// An error encountered while reading a CalculiX input deck.
///
/// `line` is 1-based. `file` is `None` for input that did not come from a
/// named file (for example [`crate::parse_deck`]); the [`Display`]
/// implementation prints `<input>` in that case, so the rendered message
/// always contains a `source:line` prefix.
///
/// [`Display`]: std::fmt::Display
#[derive(Debug, Clone, thiserror::Error)]
#[error(
    "{}:{}: {}",
    file.as_deref().unwrap_or("<input>"),
    line,
    message
)]
pub struct ParseError {
    /// Source file name when the offending line came from a file.
    pub file: Option<String>,
    /// 1-based line number.
    pub line: usize,
    /// Human readable description of the problem.
    pub message: String,
}

impl ParseError {
    /// Build an error for the given source location.
    pub fn new(file: Option<String>, line: usize, message: impl Into<String>) -> Self {
        Self {
            file,
            line,
            message: message.into(),
        }
    }
}
