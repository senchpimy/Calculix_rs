# CalculiX Rust port — regression triage

Suite: 643 decks in `../test` (642 `*.inp`; `*.rfn.inp` generated files are
skipped exactly like `../test/compare`).
Binary: `rust/target/debug/ccx-rs` (debug build, `cargo build -p ccx-cli`,
built 2026-11-18 01:04 and kept frozen for the whole sweep because other
agents were editing `ccx-io` concurrently).
Harness: `rust/crates/ccx-regression`, per-case timeout 120 s by default
(the report was generated with `--timeout 1200` so that the two very slow
dynamic/frequency decks do not make the report non-deterministic; see
"Determinism" below).

## Totals

| status | count |
|--------|------:|
| pass | 21 |
| fail | 67 |
| unsupported | 490 |
| error | 30 |
| missing reference | 34 |
| **total** | **642** |

Report files: `rust/reports/suite.md`, `rust/reports/suite.json`.

Comparison criteria are the unmodified `datcheck.pl`/`frdcheck.pl` semantics
(block maximum, relative tolerance 1e-3, line-count and NaN checks); no
tolerance was relaxed for this triage.

## FAIL groups (67 decks)

Every entry is classified from the actual files left by the last run
(`/tmp/opencode/final6`) and the reference files, not from the deck name.
`first deviation` is the first deviation recorded by the harness.

### F1 — FRD mesh expansion of 1D/2D elements is missing (7)

Reference FRD files write beams, trusses, membranes and plane elements after
the 3D expansion of `gen3delem.f` (`gen3dfrom1d.f`, `gen3dfrom2d.f`,
`gen3dtruss.f`, `gen3dmembrane.f`); the port writes the original 1D/2D
connectivity (and, for `beamp`, a different hexahedron node order).

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| truss | frd `size`, 60/86 lines | T3D2 expanded to C3D8I (13 nodes) |
| oneeltruss | frd `size`, 100/193 | T2D2 expanded to C3D8I |
| planestress4 | frd `size`, 100/199 | CPS8R expanded to C3D20 with thickness |
| simplebeampipe5 | frd `size`, 116/143 | B32R expansion + missing `ERROR` block |
| disconnect | frd `size`, 66/140 | B31/T3D2 expansion |
| zerocoeff | frd `size`, 30/42 | B31 expansion |
| boxprofile2 | frd `size`, 57/59 | B32R expanded triangle node order differs |

Source: `../src/gen3delem.f`, `gen3dfrom1d.f`, `gen3dfrom2d.f`,
`gen3dtruss.f`, `gen3dmembrane.f`, `frd.c`.
Owner: **`ccx-io`** (FRD writer).

### F2 — FRD output blocks not written (5)

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| beamperror | frd `size`, 373/640 | `ERROR` (Zienkiewicz–Zhu) block absent |
| largerot1 | frd `size`, 373/645 | `TOSTRAIN` block absent |
| dyncube | frd `size`, 74/161 | `VELO` and `ENER` blocks absent (dynamic) |
| dyncubeexp | frd `size`, 42/71 | `VELO` block absent (explicit dynamic) |
| segmentunsmooth | frd `size`, 11716/11278 | `ERROR` block absent; coordinates differ at 1e-6 |

Source: `../src/frd.c`, `frdselect.c`, `frdvector.c`, `errorestimator.f`,
`extrapolate.f`, `dynresults.f`.
Owner: **`ccx-io`** (blocks), **`ccx-solver`** (quantities).

### F3 — `*SECTION PRINT` face statistics missing (2)

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| beamp | dat `size`, 0/46 lines | "statistics for surface set", total surface force/moment, centre of gravity, area |
| capacitor | dat `size`, 0/33 | heat flux on the section (`*SECTION PRINT`, steady-state heat) |

Source: `../src/printoutface.f`, `printoutcontact.f`, `printout.f`.
Owner: **`ccx-io`** (`dat.rs`) with integrated forces from **`ccx-solver`**.

### F4 — DAT beam cross-section stress layers missing (5)

The reference writes one stress line per integration point *and* per section
point (2 integration points × 7 section points for B31/B32); the port writes
2 lines per element.

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| b31 | dat `size`, 29/89 | 2/20 rows in the stress block |
| b31nodthi | dat `size`, 27/81 | same, no thickness |
| simplebeam | dat `size`, 11/67 | stress rows + `volume` block |
| simplebeampipe1 | dat `size`, 53/193 | B32R section points |
| simplebeampipe4 | dat `size`, 29/169 | B32R section points |

Source: `../src/beamgeneralsections.f`, `beamsections.f`, `beamextscheme.f`,
`beamintscheme.f`, `printoutelem.f`, `extrapolate.f`.
Owner: **`ccx-io`** (rows) and **`ccx-beam`** (section-point stresses).

### F5 — Plane/axisymmetric output has the wrong component count (5)

Reference: `displacements (vx,vy,vz)` and six stress components; port:
`(vx,vy)` and four components.

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| axial | dat block header `(vx,vy)` vs `(vx,vy,vz)` | CAX8R components |
| planestrain | dat `size`, 20/35 + header | CPE4 components + missing `strains` |
| planestrain2 | dat `size`, 29/77 + header | CPE8 components + missing `strains` |
| planestress | dat `size`, 49/65 | CPS8R components |
| planestress2 | dat `size`, 25/41 | CPS8R components |

Source: `../src/printoutnode.f`, `printoutelem.f`, `frd.c`.
Owner: **`ccx-io`** (`dat.rs`).

### F6 — DAT missing `strains` block (1, plus F5 decks)

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| beammrlin | dat `size`, 797/1315 | `strains` block absent; `*EL PRINT, ELSET=EALL` requests `E` |

Source: `../src/printoutelem.f`, `extrapolate.f`.
Owner: **`ccx-io`**.

### F7 — Output request uses the element section set instead of the requested ELSET (1)

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| beamd2 | dat `size`, 530/530, stress header `for set B1` vs `for set EALL` | `*EL PRINT, ELSET=EALL` ignored; header and selection use `B1` |

Source: `../src/printoutelem.f` (set selection).
Owner: **`ccx-io`**.

### F8 — Centrifugal load / `S,CENT` output wrong (2)

| deck | first deviation | missing/wrong feature |
|------|-----------------|-----------------------|
| achtelc | dat `size`, 157/168; displacement 2: `-3.7996e-4` vs `-3.8002e-6` | `*DLOAD, CENTRIF` magnitude/axis; missing "centrifugal force" block |
| achtelp | dat `size`, 157/168; stress header `SET2` → `EALL` | missing `*EL PRINT S,CENT` block |

Source: `../src/dloads.f`, `e_c3d_cs_se.f`, `printoutelem.f`.
Owner: **`ccx-solver`** (load) and **`ccx-io`** (S,CENT block).

### F9 — Beam formulation (B31/B32) numerical differences (5)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| beamlin | dat `size`, 31/79; node 2 `1.25e-2` vs `1.2430e-2` | B32 transverse displacement (shear deformation/rotation) |
| simplebeampipe2 | node 1 `0.914959` vs `0.904305` (1.18 %) | B32R pipe section |
| beammpc | node 105 `1.88e-3` vs `2.62e-3` (1.9 %) | beam MPC/end release |
| rot1 | node 10 `1.12875e-2` vs `1.04538e-2` (0.49 %) | B32 rotation constraint |
| rot2 | same as rot1 | B32 rotation constraint |

Source: `../src/beamsections.f`, `beamgeneralsections.f`, `beammpc.f`,
`beamintscheme.f`, `e_beam*.f`.
Owner: **`ccx-beam`**.

### F10 — 3D solid/constraint static cases wrong (3)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| beampfix | 992 devs, step 2 time 2.0 node 22 `0` vs `0.175376` (37 %) | `*BOUNDARY,FIXED` / `*CLOAD,OP=NEW` step semantics not honoured |
| beampic | 129 devs, `-4.087e-5` vs `-1.862e-4` | static solve differs by 1.6e-3; `SOLVER=` parameter is ignored by the parser |
| edgeload | dat `size`, 4096/6121; node 2 `1.259918e-6` vs `1.259921e-6` | needs investigation: S8 + SPRINGA model writes more output rows than the reference |

Source: `../src/loads.f`/`dloads.f`, `../src/mpc*.f`, `../src/spooles*.c`,
`../src/e_c3d*.f`.
Owner: **`ccx-solver`** / **`ccx-fem`**.

### F11 — Shell formulation (S8R) numerical differences (7)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| shell3 | dat `size`, 129/121 and frd 156/365 | S8R shell stiffness/output |
| shell6 | frd `DISP` line 53 `-1.25242e-3` vs `-1.25744e-3` | shell kinematics |
| shell6rot2 | `-6.26214e-4` vs `-6.28722e-4` | shell kinematics |
| shell7 | `-1.95942e-3` vs `-1.86672e-3` (1.5 %) | shell kinematics |
| shell7rot | `9.4619e-4` vs `1.31997e-3` (8.5 %) | shell rotation |
| shell7rot2 | `-9.79716e-4` vs `-9.33366e-4` (1.1 %) | shell rotation |
| rot4 | dat `size`, 306/178 (extra temperature block) | shell output requests + rotation |

Source: `../src/shellsections.f`, `extrapolateshell.f`, `gen3dfrom2d.f`,
`e_c3d*.f`.
Owner: **`ccx-shell`** / **`ccx-fem`**.

### F12 — Dynamic solver (10)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| cube2 | dat `size`, 10303/1136; increment time 0.30 vs 0.35 | direct-integration increment schedule |
| dashpot5 | dat `size`, 163/293 | missing `velocities` block and increments |
| dashpot6 | node `1.09465e-1` vs `1.09588e-1` | dashpot time integration |
| equrem1 | 105 devs, `5.64554e-9` vs `5.48987e-9` | dynamic + equation removal |
| zerovel | dat `size`, 120/40 | velocity output/increments |
| press_expl_c3d8i | dat `size`, 10/17 | explicit dynamic increments |
| beamexpdy1 | `-6.90e29` vs `-1.46e-2` | explicit stability (blow-up) |
| beamimpdy1 | `-1.47198e-2` vs `-1.47603e-2` | implicit dynamic |
| beamimpdy1nodirect | `-5.84626e-2` vs `-5.93343e-2` (1.5 %) | implicit dynamic |
| beamimpdy2 | `-2.34029e-2` vs `-2.39473e-2` (2.3 %) | implicit dynamic |

Source: `../src/dyna.c`, `dynamics.f`, `dynboun.c`, `dynresults.f`,
`direct.c`.
Owner: **`ccx-solver`** (`dynamic.rs`) / **`ccx-dynamics`**.

### F13 — Heat-transfer solver (6)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| beamhtcr2 | dat `size`, 7203/1803 | transient stepping/output frequency |
| oneel20df2 | temperatures `-6.952381` vs `-2.0` | nonlinear heat / boundary |
| oneel20fi2 | dat `size`, 2.6 M/731 | runaway increments/output |
| oneel20fi3 | dat `size`, 2.7 M/759 | runaway increments/output |
| oneel20rs | dat `size`, 63/123; time 1.0 vs -0.5 | initial steady state / negative time |
| dam | temperatures `8.532446` vs `8.515679` (0.2 %) | heat + damage material |

Source: `../src/heattransfers.f`, `thermmodel.f`, `heat*.f`.
Owner: **`ccx-solver`** (`heat.rs`) / **`ccx-thermal`**.

### F14 — Frequency / modal solver (7)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| beamf | 6 devs, `4.869245e12` vs `4.887708e12` (3.8e-3) | complex eigenfrequencies |
| beamf3 | 12 devs, `2.330596e11` vs `2.210906e11` (2.4e-3) | complex eigenfrequencies |
| beamfsms | 21 devs, `2.330596e11` vs `9.876191e10` (6.6 %) | modal damping |
| boxprofile | 11 devs, `1.656282e6` vs `1.723986e6` | B32R eigenfrequencies |
| uprofile | 20 devs, `1.178477e4` vs `2.608863e5` | B32R eigenfrequencies |
| beamdy20 | dat `size`, 65/100 | frequency + dynamic output |
| beamf4 | dat `size`, 65/3 | modal dynamic output (should be 3 lines) |

Source: `../src/arpack.c`, `modaldynamics.f`, `modaldampings.f`,
`writeev.f`.
Owner: **`ccx-solver`** (`frequency.rs`).

### F15 — FRD integration-point count (1)

| deck | first deviation | wrong feature |
|------|-----------------|---------------|
| oneel | frd `size`, 77/76; `100CL` record declares 9 IPs vs 8 | CPE8 FRD extrapolation IP count |

Source: `../src/frd.c`, `extrapolate.f`.
Owner: **`ccx-io`**.

## UNSUPPORTED groups (490 decks)

Classified from the parsed model (`Model` fields that `ccx-solver` never
reads, element/procedure support tables) and a text scan for keywords whose
owning crate is not linked by `ccx-cli`. These are **not** failures.

| count | missing feature | decks (examples) | source in `../src` | owner |
|------:|-----------------|------------------|--------------------|-------|
| 105 | fluid network element `D` | `channel1`, `pipe`, `gaspipe1`, `branch1`, … | `elements.f`, `network*.f`, `frdnet.f` | `ccx-fluid` |
| 83 | geometric nonlinearity `NLGEOM` | `beamcom`, `beamp1rotate`, `pendel`, … | `nonlingeo.c`, `e_c3d*.f` | `ccx-nonlinear` |
| 65 | contact pairs | `contact1`…`contact19`, `hueeber*`, `punch1` | `contact.c`, `contactpairs.f`, `gap*.f` | `ccx-contact` |
| 34 | tie constraints | `beamptied1`, `coupling13`, `segment*`, … | `gentiedmpc.f`, `createtiedsurfs.f` | `ccx-contact` |
| 26 | non-isotropic elasticity (`TYPE=ORTHO/ANISO/ENGINEERING CONSTANTS`) | `anipla*`, `aniso`, `beampo*`, `shell4` | `anisotropic.f`, `elastics.f` | `ccx-fem` / `ccx-material` |
| 20 | user material subroutine | `beamcr2`, `crackII*`, `leifer2`, `sc123` | `call_external_umat*.c`, `usermaterials.f` | `ccx-material` |
| 20 | thermal expansion in a structural step | `beamt*`, `beam20t`, `shell1lin`, `thermomech*` | `thermmech*.f` (absent), `elastics.f` | `ccx-solver` / `ccx-fem` |
| 18 | sensitivity / optimisation | `opt1`, `opt3`, `sensitivity_*`, `sens3d` | `sensitivitys.f`, `sensi_coor.c`, `frd_sen.c` | `ccx-opt` |
| 16 | fluid element `F3D8/F3D8R` | `couette1`, `coucyl`, `poi2dturb` | `cfd*.f`, `e_c3d_u.f` | `ccx-cfd` |
| 12 | couplings / kinematic constraints | `coupling1`…`coupling12`, `cyl` | `kinematic*.f`, `distributingcouplings.f` | `ccx-contact`/`ccx-solver` |
| 12 | mesh refinement | `circ10p`, `segmentsmooth*`, `contact4tetrefine` | `refinemesh.c`, `refinemeshs.f` | `ccx-remesh` |
| 9 | submodelling | `submodel*`, `beamf*submodel` | `submodels.f`, `interpolsubmodel.f` | `ccx-submodel` |
| 9 | `DCOUP3D` / distributing coupling elements | `distcoup*`, `beammrlin*`, `pret3` | `distributingcouplings.f` | `ccx-contact` |
| 7 | pre-tension sections | `pret1`…`pret7`, `thread` | `pretensionsections.f` | `ccx-solver` |
| 6 | coordinate transforms | `segment*`, `disk2`, `beamprot` | `transforms.f`, `transformfs.f` | `ccx-solver` |
| 6 | user element `US3` | `freq_test`, `lin_stat_*` | `matrix2userelem.f`, `e_c3d_us3.f` | `ccx-fem` |
| 5 | restart `READ` | `beamread*`, `beamhtfc2` | `restartread.f`, `restartshort.f` | `ccx-restart` |
| 3 | buckling | `beam8b`, `beamb*` | `buckles.f` | `ccx-solver` |
| 3 | substructure/superelements | `beampsuper*`, `beamfsuper` | `substructuregenerates.f` | `ccx-substructure` |
| 3 | Green-function analysis | `green1`, `green3`, `green4` | `greens.f` | `ccx-opt` |
| 3 | electromagnetics | `induction1..3` | `electromagnetics.c` | `ccx-em` |
| 3 | user element `U1` | `userbeam*` | `matrix2userelem.f` | `ccx-fem` |
| 4 | heat driver without CAX/B32 support | `ax6ht`, `axrad`, `axrad2`, `wire` | `heattransfers.f` | `ccx-solver` |
| 2 | viscous procedure | `beamcr`, `beampiso2` | `viscos.f` | `ccx-material` |
| 2 | initial plastic strain | `inistrain`, `inistrain2` | `plastics.f` | `ccx-solver` |
| 2 | Mohr–Coulomb material | `mohr1`, `mohr2` | `mohrcoulomb*.f` | `ccx-material` |
| 2 | user-defined initial conditions | `resstress2`, `resstress3` | `call_external_umat*.c` | `ccx-material` |
| 2 | procedure `Other` (`*SUBSTRUCTURE`) | `substructure`, `substructure2` | `substructuregenerates.f` | `ccx-substructure` |
| 1 | design variables | `beam_sens_ps13` | `sensi_coor.c` | `ccx-opt` |
| 1 | coupled temperature–displacement | `beamheatplas` | heat + `e_c3d_th.f` | `ccx-solver` / `ccx-thermal` |
| 1 | `*NO ANALYSIS` | `beamnoan` | `calinput.f` | `ccx-solver` |
| 1 | random response (`*ROBUST DESIGN`) | `beamprand` | `randomfieldmain.c` | `ccx-random` |
| 1 | rigid body | `beamprb` | `rigidbodys.f`, `rigidmpc.f` | `ccx-solver` |
| 1 | step change of section | `changesolidsection` | `changematerials.f` | `ccx-solver` |
| 1 | contact `*SURFACE INTERACTION` | `contactdeleteelement` | `contact.c` | `ccx-contact` |
| 1 | initial stress (`*INITIAL CONDITIONS, TYPE=STRESS`) | `resstress1` | `initialstress.f` | `ccx-solver` |

## ERROR groups (30 decks)

Not failures of the numerical comparison: the harness could not obtain a
comparable pair of files.

| count | cause | decks | owner |
|------:|-------|-------|-------|
| 14 | parser rejects a valid `*ELEMENT`/`*NSET` construct | `achtel2/9/29/cas`, `dloadlinI/f`, `beamequset`, `cubenewt`, `equrem2/3/4`, `patch_c3d8i`, `planestress3`, `scheibe` | `ccx-input` |
| 6 | singular heat-transfer matrix | `acou1`, `acou2`, `aircolumn`, `beamhtbo`, `beamth`, `tempdiscon` | `ccx-solver`/`ccx-thermal` |
| 3 | singular static system | `contact4tet`, `interface1`, `mass3` | `ccx-solver` |
| 2 | explicit MPC references a missing dof | `beam8p_mpc`, `opt2` | `ccx-solver` |
| 2 | eigenvalue failure (`non-finite vector`, `M` not positive definite) | `beam8pjc`, `beamfsh1` | `ccx-solver` |
| 2 | heat load/iteration not implemented | `beamhtbf` (`*DFLUX,BF`), `beamhtcr` (Newton) | `ccx-solver` |
| 1 | timeout >1200 s | `beamdy7` | `ccx-solver` (performance) |

## MISSING REFERENCE (34 decks)

These decks run and produce a `-5` FRD component block, but `../test` has no
`.frd.ref` for them; `../test/compare` reports the same condition
(`"<name>.frd.ref does not exist"`). Their `.dat` comparison passes, so this
is a hole in the reference set, not a solver failure.

`beam8f`, `beamf2`, `beamfstrucdamp`, `beamdy1`–`beamdy19` and the `*bm`/
`*dd` variants, `dashpot1`–`dashpot3`, `dloadlin20f`, `mass2`, `shellf`,
`shellf2`, `simplebeampipe3`, `spring4`, `spring5`.

Owner of the reference gap: test maintenance; the harness behaviour
(`Status::MissingReference`) is correct.

Parser defects (for `ccx-input`, not fixed here):

* element lines with more values than `nope+1` must ignore the surplus
  (`../src/elements.f` reads only `min(n,nope+1)`; `dloadlinI/f` and the
  `beam_sens_*` decks rely on this);
* `*NSET, GENERATE`/`*NSET` must tolerate node ids that do not exist
  (`achtel2`, `scheibe`, `multistage_radial`, `planestress3dsens`);
* `*EQUATION, REMOVE` and its `node, dof` data form (`equrem2/3/4`);
* `*ORIENTATION` with six numbers (`beampo4/5`);
* blank fields in `*BOUNDARY` (`hueeber1*`);
* `*DLOAD` without a magnitude (`*NEWTON`, `cubenewt`).

## Prioritised backlog (impact = decks unblocked)

| # | action | crate | unblocks |
|---|--------|-------|---------:|
| 1 | Fluid network elements `D` + `F3D8` + `DCOUP3D` | `ccx-fluid`, `ccx-cfd` | 131 |
| 2 | Contact, tie and surface interaction | `ccx-contact` | 100 |
| 3 | `NLGEOM` (geometric nonlinearity) | `ccx-nonlinear` | 83 |
| 4 | Non-isotropic elasticity (`TYPE=ORTHO/ANISO`) | `ccx-fem`, `ccx-material` | 26 |
| 5 | Thermal expansion in structural steps | `ccx-solver`, `ccx-fem` | 20 |
| 6 | User materials / user elements | `ccx-material`, `ccx-fem` | 29 |
| 7 | FRD 3D expansion + missing FRD/DAT output blocks | `ccx-io` | 29 |
| 8 | Sensitivity / optimisation output | `ccx-opt` | 19 |
| 9 | Dynamic stepping, velocities, explicit stability | `ccx-solver` | 10 |
| 10 | Beam and shell formulations + section-point output | `ccx-beam`, `ccx-shell` | 12 |
| 11 | Frequency/modal solver | `ccx-solver` | 7 |
| 12 | Heat transient stepping + heat element support | `ccx-solver`, `ccx-thermal` | 11 |
| 13 | Parser fidelity fixes from the ERROR list | `ccx-input` | 12 |
| 14 | Mesh refinement, submodelling, restart, transforms, substructure | `ccx-remesh`, `ccx-submodel`, `ccx-restart`, `ccx-substructure` | 37 |
| 15 | Pre-tension, initial strain/stress, section change, no-analysis | `ccx-solver` | 14 |

## Determinism and harness changes

* `write_report`/`write_json` no longer render wall-clock durations (they
  differed between runs); the reports now depend only on the cases.
* A per-case timeout was added (`--timeout`, default 120 s). A timed-out
  deck is killed and reported as `Status::Error`, so one hanging deck cannot
  stall the suite.
* Fixed a harness bug that deleted the per-case directory before reading
  `ccx-rs`'s stderr, which had hidden every solver error message.
* Classification was extended without relaxing any comparison: implemented
  procedures (`Frequency`, `Dynamic`, `HeatTransfer`) are now run instead of
  being called unsupported; non-isotropic elasticity, thermal expansion,
  contact/tie/coupling/rigid-body/transform/restart/model-feature decks and
  wave-5..7 keyword decks are classified `Unsupported` from the model or
  from the deck text (including decks that cannot be parsed, e.g. fluid
  networks and `*RESTART, READ`).
* The report is byte-identical across two full runs when the timeout is
  large enough that no deck is cut off on a boundary: two complete runs with
  `--timeout 1200` produced identical `suite.md` and `suite.json` files.
  At the default 120 s, several dynamic/frequency decks finish right at the
  boundary and their status may flip between `Error(timeout)` and
  `MissingReference`; that is a property of the timeout, not of the
  comparison.
