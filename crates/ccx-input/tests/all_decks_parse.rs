//! Every reference deck parses.
//!
//! TRIAGE8's real ERROR/Unsupported groups are solver/material limits, not
//! read failures.  This test locks that in: all 642 sampled `*.inp` files
//! (`*.rfn.inp` excluded like `../test/compare`) must reach a model, including
//! the partial `*RESTART, READ` decks whose mesh comes from the `.rin` file.

use std::path::Path;

#[test]
fn every_reference_deck_parses() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../test");
    let mut failures = Vec::new();
    let mut count = 0;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().and_then(|extension| extension.to_str()) != Some("inp") {
            continue;
        }
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if name.ends_with(".rfn.inp") {
            continue;
        }
        count += 1;
        if let Err(error) = ccx_input::parse_file(&path) {
            failures.push(format!("{name}: {error}"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
    assert_eq!(count, 642, "reference deck count changed");
}
