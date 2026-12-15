# Contact backlog 11 — explicit mass rule, master reaction partition, contact3

Owner: `rust/crates/ccx-contact`; minimal call-site changes in
`ccx-solver` (`contact.rs`). `dynamic.rs`, `nonlinear.rs` were not edited (the
other agent already integrated the proximal path into `dynamic.rs`; the
remaining one-line changes are reported below). No change to `../src`,
`../test`, `../doc` or the workspace manifest.

## 1. `contact3` regression (restored)

`ccx-input` records every `*CONTACT PAIR` in `Model::adjust` in canonical
form. A pair without `ADJUST=` produces `surface = slave`, `value = None`,
`nset = None`. `adjust_requests` treated `value = None` as `INFINITY` and
removed the initial overclosure of `contact3` (slave 0.02 inside the master).

Fix in `ccx-solver/src/contact.rs`: skip canonical entries with
`value.is_none() && nset.is_none()`. Numeric and named-set adjustments stay.
`golden_contact3_node_to_surface_linear` is green again and `punch2` is now
identical to `punch1` (19.92 %), matching the identical references.

## 2. Explicit mass for massless contact — source analysis

Sources read:

* `../src/e_c3d.f` lines 2276-2330 ("lumping the mass matrix for explicit
  dynamics"): the block is guarded by
  `if((mass.eq.1).and.(iexpl.gt.1).and.(mortar.ne.-1))`. For **`mortar == -1`
  (the massless method) the lumping is skipped**: the element mass remains the
  **consistent** mass matrix. For the other explicit cases the diagonal is
  scaled: `factore = summass*alp/(1+alp)/sume` for vertices and
  `factorm = summass/(1+alp)/summ` for mid-side nodes (`alp = 0.2917` for
  C3D20, `0.1203` C3D10, `0.2141` C3D15; the C3D8 case is uniform
  `summass/sume`).
* `../src/massless.c` lines 609-620 (`qb = Kbb^-1*(Wb*al - qi_kbi + fexb)`)
  and the internal velocity update: the contact boundary nodes are massless;
  the internal mass matrix is the consistent `M_ii`.
* `../src/lump.f`: row-sum lumping (`adl_i = a_db + sum a_ub`), used for the
  implicit/damped matrix, not the explicit massless mass.
* `xmass` in `e_c3d.f` is the density `rhcon(1,1,imat)` (body force and
  `summass`), not a separate mass rule.
* `calcstabletimeinccont.f`: contact-limited explicit step for the penalty
  cases (`mortar != -1`); it is skipped for massless.

So the correct option is:

```text
massless (mortar == -1): consistent M, boundary (contact) nodes massless
other explicit          : CalculiX lumped diagonal (summass scaling;
                          C3D20/10/15 use alp for vertex vs mid-side)
```

`ccx-solver::contact::explicit_mass_is_consistent(model)` now exposes this
predicate (true when every contact pair is `TYPE=MASSLESS`). The current
`dynamic.rs` still takes the **raw diagonal** of the consistent matrix for
every explicit step (`m[i*n+i]`), which is neither the CalculiX lumped mass
nor the massless consistent mass. Measured on `contact15` (first printed
step, `u_z` of node 23):

| mass used by the driver | first `u_z` |
|---|---:|
| reference | `-4.807692e-5` |
| raw diagonal of consistent (current) | `-5.408654e-5` (+12.5 %) |
| full consistent | `-3.205128e-5` (-33 %) |
| CalculiX HRZ-scaled C3D8 | `-1.6026e-5` |

The reference is between the raw diagonal and the full consistent matrix; the
massless method removes the boundary inertia (`M_ii`) and projects `U_b`
quasi-statically, which the `MasslessPartition`/proximal path does. The
current `dynamic.rs` (other agent, edited concurrently) already keeps the
consistent matrix and masks the slave+master boundary rows/columns, and still
prints `-5.408654e-5` (12.5 % high). Source read of `massless.c` lines
470-620 shows the remaining difference in the **step order**:

```text
CalculiX: U_b^k = Kbb^-1 (F_b - Kbi U_i^k + W lambda^k)   (boundary first)
          then V_i^{k+1/2}, U_i^{k+1}                       (internal second)
dynamic.rs: explicit central difference computes U_i^{k+1} first, then
            contact_project overwrites U_b with the proximal result
```

`massless.c` solves the boundary from `U_i^k` (the previous/current internal
displacement) before the internal Verlet update; the driver projects with the
already updated `new_u`. This changes the first coupled step and accumulates
(the reported 12.5 % → 39 % growth). `evaluate_massless_proximal` accepts the
displacement/previous vectors explicitly, so the driver owner can call it
before the internal update (or pass the old `u` to the projection and use its
`U_b` in the internal RHS).

## 3. Active set / master reaction partition

`MasslessPartition::from_blocks(blocks, node_dofs, n_dofs)` now builds the
`b` partition from **both** slave and master nodes carrying
`ContactBlock::node_weights` (the `W_b` rows of `expand_auw.f`). Using only
the slave nodes (as `dynamic.rs` currently does in `contact_project`) drops
the master reactions from `K_bb`/`W_b`, losing the master contribution and
making the error grow. The dynamic driver should replace its `slaves` set
with `MasslessPartition::from_blocks`; the function is tested on a patch with
master reactions.

`massless_operator` recomputes the active set from `gap >= -activation` at
every call (`detectactivecont.f`), while the proximal iteration keeps the
active set fixed during its inner loop. `gap_rate0` is accepted and currently
empty (zero) in the driver; the hook to pass the prescribed gap rate is in
place.

## 4. `thread` / `metalforming`

Both are solver timeouts (>1200 s in TRIAGE14), not a contact-surface
non-convergence:

* `thread`: pre-tension section + `SURFACE TO SURFACE` contact with
  `ADJUST=0.1` and a tie; `apply_adjust_to_model` already shifts the reference
  mesh, the remaining cost is the sparse contact/pretension solve.
* `metalforming`: node-to-surface contact with plasticity and a large load
  step; the active-set/Newton cost is in the solver, not in the contact laws.

No `ccx-contact` change is applicable beyond the existing hooks; reported for
the solver owner.

## 5. Tests and validation

`cargo test -p ccx-contact`: **88 tests, all green**
(15 lib + 22 contact + 31 face_contact + 7 large_sliding + 5 massless +
8 thermal).

New/updated:

* `massless_one_face_one_slave_complementarity` uses
  `MasslessPartition::from_blocks` and asserts the master reactions are in
  the partition;
* `massless_models_keep_the_consistent_explicit_mass` in `ccx-solver` checks
  the new predicate;
* the proximal tests (one face, two slaves, Coulomb projection, no tension,
  partition/errors) remain green.

`cargo clippy --all-targets -p ccx-contact -p ccx-solver`: no warnings from
these crates (the two `ccx-expand` `composite_pressure` warnings are
pre-existing in another crate).

`cargo test -p ccx-solver`: all green (93 + 13 + 5 + 10 + 16 + 40 + 4 + 15).

`cargo test -p ccx-cli --test golden`: **28/28**.

## 6. Deck status

| deck | before | now |
|---|---|---|
| `contact3` | golden FAIL (47 dev.) | **PASS** |
| `contact15` | DAT/FRD 689/624 lines | **line counts exact** (1403/1403, 1237/1237); first `u_z` -5.408654e-5 vs -4.807692e-5 (12.5 %); later deviations 22145 % / 2.23e6 % |
| `contact16` | 689/624 lines | **1403/1403, 1237/1237**; first 12.5 %; 7178 % / 4.48e5 % |
| `contact17` | 689 lines | **1403/1403**; first 12.5 %; 7178 % |
| `contact19` | 918/1837 FRD lines (TRIAGE14) | **1837/1837 FRD**, DAT empty; numeric 7178 % |
| `contact1/4/5/6/4_mortar` | pass | pass |
| `thread`, `metalforming` | >1200 s | unchanged (solver timeout) |

Note: the exact line counts on contact15/16/17/19 come from the other agent's
proximal integration in `dynamic.rs`; this wave only exposes the mass/partition
hooks and the contact3 fix.

## 7. Remaining hooks for the dynamic owner

1. Call the proximal boundary solve **before** the internal central-difference
   update (`massless.c` order: `U_b^k`, then `V_i^{k+1/2}`, then
   `U_i^{k+1}`), or pass the old `u` to `evaluate_massless_proximal` and use
   its `U_b` in the internal RHS. This is the remaining 12.5 % → 39 %
   first-step coupling.
2. Replace the slave-only `slaves` set in `contact_project` with
   `ccx_contact::MasslessPartition::from_blocks(blocks, &node_dofs,
   massless_ndof)` so master reactions and `K_bb` include both surfaces.
3. Pass the prescribed `gap0dot` if non-zero (`gap_rate0` slot).
4. `explicit_mass_is_consistent(model)` is exposed for the driver to select
   consistent `M` for massless (`e_c3d.f` skips lumping for `mortar == -1`);
   the current driver already masks the boundary rows/columns of the
   consistent `M`.
