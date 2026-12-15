//! INP deck parser for the CalculiX Rust port.
//!
//! The parser reads a CalculiX/Abaqus style input deck and produces a
//! [`ccx_model::Model`]. Keywords and parameters are case insensitive, `**`
//! starts a comment and `*INCLUDE` files are expanded relative to the file
//! that contains them.
//!
//! ```
//! let deck = "\
//! *NODE, NSET=NALL
//! 1, 0., 0., 0.
//! 2, 1., 0., 0.
//! *ELEMENT, TYPE=T3D2, ELSET=EALL
//! 1, 1, 2
//! ";
//! let model = ccx_input::parse_deck(deck).unwrap();
//! assert_eq!(model.nodes.len(), 2);
//! assert_eq!(model.elements[0].nodes, [0, 1]);
//! ```
//!
//! Unknown keywords are skipped (the reason is collected as a warning by
//! [`parse_file_with_warnings`]); malformed data of a known keyword is
//! reported as a [`ParseError`] carrying the 1-based line number and, when
//! available, the source file name.

mod error;
mod keywords;
mod lexer;
mod parser;

use std::path::Path;

pub use error::ParseError;

/// Parse an input deck from a file, resolving `*INCLUDE` files relative to it.
pub fn parse_file(path: &Path) -> Result<ccx_model::Model, ParseError> {
    parse_file_with_warnings(path).map(|(model, _)| model)
}

/// Like [`parse_file`], but also returns warnings for skipped constructs.
pub fn parse_file_with_warnings(
    path: &Path,
) -> Result<(ccx_model::Model, Vec<String>), ParseError> {
    let lines = lexer::expand_file(path)?;
    parser::parse(lines)
}

/// Parse a deck from a string.
///
/// `base_dir` is the directory used to resolve `*INCLUDE`; pass `None` when
/// the deck is self contained (an `*INCLUDE` then becomes an error).
pub fn parse_str(src: &str, base_dir: Option<&Path>) -> Result<ccx_model::Model, ParseError> {
    parse_str_with_warnings(src, base_dir).map(|(model, _)| model)
}

/// Like [`parse_str`], but also returns warnings for skipped constructs.
pub fn parse_str_with_warnings(
    src: &str,
    base_dir: Option<&Path>,
) -> Result<(ccx_model::Model, Vec<String>), ParseError> {
    let lines = lexer::expand_source(src, None, base_dir)?;
    parser::parse(lines)
}

/// Parse a self contained deck (no `*INCLUDE` support).
pub fn parse_deck(src: &str) -> Result<ccx_model::Model, ParseError> {
    parse_str(src, None)
}
