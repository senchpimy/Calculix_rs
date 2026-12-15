# Hotfix 34 — zero-byte `.dat` and sensitivity header

Scope: `rust/crates/ccx-cli` only.  No other crates, `../src`, `../test`,
`../doc` or manifest changed.

## 1. Empty `.dat` regression (21 pass → fail)

Cause: `append_energy_dat` in `ccx-cli/src/main.rs` read the `.dat` written by
`ccx-io` and unconditionally rewrote it as `lines.join("\n") + "\n"`.  For a
deck with no output blocks the writer leaves a zero-byte file, so this turned
it into a single `0a` byte.

Fix:
* `append_energy_dat` returns without writing when the input is empty and only
  writes when an `ELSE`/`ELKE`/`CELS` insertion actually happened;
* `expand_user_element_displacements_dat` also skips empty input.

Verified on all 21 decks (`beamp1rotate`, `beamp2`, `beamp_ciarlet`,
`boxprofile2`, `changesolidsection`, `contact19`, `cubef2f3`, `dyncube`,
`dyncubeexp`, `gap2`, `largerot1`–`5`, `membrane1`, `membrane2`, `oneel`,
`patch_c3d8i`, `shell6`, `shell6rot2`): `datcheck` clean.  `beamp2` and
`contact19` `.dat` are byte-identical (`cmp`) to the zero-byte references.

## 2. `sensitivity_I` / `sensitivity_VII` header width

`append_sensitivity_dat` wrote the `FUNCTION ... NAME` header with a 60-column
`NAME` field padded to 80, while the response rows keep 80 columns.  The
reference header is 115 bytes (60-column name column), data rows 135 bytes.
Changed the header field width to 60.

`datcheck` clean and `cmp` byte-identical (582 bytes) on both decks; also fixed
the earlier trailing-line count.

## 3. Debug vs release verification (TRIAGE19 note)

Built the current debug binary (`cargo build -p ccx-cli`) and reran:

| deck | debug result | debug time |
|---|---|---:|
| `contact12` | PASS dat + frd | 0.96 s |
| `segment1` | PASS dat | 0.05 s |
| `damage1` | PASS dat + frd | 61.8 s |
| `damage2` | PASS dat | 61.8 s |

No release/debug discrepancy: the current debug tree reproduces the SOLVER32
results.  TRIAGE19's failures came from a debug binary built before those
changes were integrated.

## 4. Tests / quality

* New golden test `dat_without_output_requests_is_zero_bytes`
  (`crates/ccx-cli/tests/golden.rs`): runs a minimal `C3D8` deck without any
  output request and asserts the `.dat` metadata length is 0.
* `cargo test -p ccx-solver -p ccx-cli`: all green (29 CLI golden, 98 solver
  lib, 13 API, 5 tie, 10 elements, 16 expansion, 58 fluid, 4 procedures,
  15 statics, doctests).
* `cargo clippy --all-targets -p ccx-solver -p ccx-cli`: no warnings from
  these crates (only the nine pre-existing manifest warnings).
* `cargo fmt --all --check`: clean.
