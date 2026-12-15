# Contact backlog 13 — explicit spring scaling API, increment schedule, N2F review

Owner: `rust/crates/ccx-contact` only. No edits to `dynamic.rs`,
`nonlinear.rs`, `src/`, `test/`, `doc/`, the workspace manifest or other
crates. New additive module `crates/ccx-contact/src/explicit.rs` exported
from the crate root; new integration tests `tests/explicit.rs` and one
face-contact test.

## 1. Selective contact-spring scaling (`calcstabletimeinccont.f`)

### Source formulas

Per contact spring element (`calcstabletimeinccont.f` lines 68–184):

```text
springfac = 1                 node-to-face (mortar == 0)
springfac = 0.1               face-to-face (mortar == 1)
K         = elcon(2)          pressure-overclosure stiffness (linear)
A         = springarea(1)     representative area of the spring point
xmacont   = max_{active j=1..3} adb(nactdof(j, node))

master    = mean of master xmacont   (N2F: sum/(nope-1); F2F: sum/nopem)
slave     = sum  of slave  xmacont   (N2F has one slave node)
            mean of slave  xmacont   (F2F: sum/nslave)
if master <= 0: master = slave
else if slave <= 0: slave = master
if master <= 0 and slave <= 0: skip spring (source `cycle`)

springmm = master / 2
springms = slave  / 2
xk       = K * A
smscale  = springfac * critom * sqrt(springmm*springms /
                                     ((springmm+springms)*xk))
dtcont   = min(smscale)
```

`critom` (`calcstabletimeinccont.f` lines 54–64, `damping = 0`):

```text
bet    = (1-alpha)^2 / 4
gam    = 1/2 - alpha
denom  = gam + 2*alpha*(gam - bet)
critom = 0.98 * sqrt(2*denom) / denom      (= 1.96 for alpha = 0)
```

Scaling rule (`calcstabletimeinccont.f` lines 186–234, `safefac = 0.8`):

```text
if dtcont < dtset/0.8:
    target = dtset/0.8
    mscalmethod = 3 if mscalmethod == 1 else 2
    for each spring:
        smscale = 1                         if dt_e >= target
        smscale = (dt_e / target)^2         otherwise
    abort if target/dtcont > 1e10
    dtset = target * 0.8                    (original dtset)
else:
    mscalmethod = 1 if mscalmethod == 3
                = 0 if mscalmethod == 2
                = unchanged otherwise
    all springs keep scale 1
dtcont_returned = dtcont * 0.8
```

Both the normal contact force stiffness and the friction stick slope are
multiplied by `smscale(nelem)` when `mscalmethod == 2 || 3`:
`springforc_f2f.f` lines 191–196 / 274–279 and `springforc_n2f.f` lines
304–306 / 421–424. Scaling both by the same factor keeps the Coulomb ratio
`mu*p` consistent.

### Additive API (`ccx_contact::*`)

```rust
pub const CONTACT_SAFETY_FACTOR: f64 = 0.8;
pub const NODE_TO_FACE_SPRING_FACTOR: f64 = 1.0;
pub const FACE_TO_FACE_SPRING_FACTOR: f64 = 0.1;

pub enum ContactSpringKind { NodeToFace, FaceToFace }
impl ContactSpringKind { pub fn spring_factor(self) -> f64; }

pub enum ExplicitContactError {
    InvalidOption(&'static str), NonFinite(&'static str),
    NonPositive(&'static str), Divergence { ratio: f64 },
    NodeOutOfRange { node: usize, len: usize },
}

pub fn explicit_critom(alpha: f64) -> Result<f64, ExplicitContactError>;

pub fn contact_spring_stable_increment(
    kind: ContactSpringKind, stiffness: f64, area: f64,
    master_masses: &[f64], slave_masses: &[f64], alpha: f64,
) -> Result<Option<f64>, ExplicitContactError>;   // None = source cycle

pub fn contact_block_spring_stable_increment(
    block: &ContactBlock, node_masses: &[f64], stiffness: f64,
    area: f64, kind: ContactSpringKind, alpha: f64,
) -> Result<Option<f64>, ExplicitContactError>;

pub struct ContactScalingOptions {
    pub dtset: f64, pub mscalmethod: i32, pub safety_factor: f64,
}
pub fn scale_contact_springs(
    stable_times: &[Option<f64>], options: &ContactScalingOptions,
) -> Result<ContactSpringScalingResult, ExplicitContactError>;

pub struct ContactSpringScalingResult {
    pub smscale: Vec<f64>,            // effective multiplier, 1 if inactive
    pub scaled: Vec<bool>, pub scaled_count: usize,
    pub raw_stable: Vec<Option<f64>>, pub dtcont_raw: Option<f64>,
    pub dtcont: f64,                  // raw * safety_factor, inf if none
    pub dtset: f64, pub scaling_target: f64,
    pub contact_scaling_active: bool, pub mscalmethod: i32,
}
impl ContactSpringScalingResult {
    pub fn scaled_penalty(&self, index: usize, stiffness: f64) -> f64;
    pub fn effective_normal_stiffness(&self, index: usize, k: f64) -> f64;
    pub fn effective_stick_slope(&self, index: usize, kt: f64) -> f64;
}
```

`contact_block_spring_stable_increment` maps an evaluated `ContactBlock`
directly: negative `node_weights` are master nodes (`-psi_b`), positive
weights are slave nodes (`+phi_a` / `+1`), `block.area` is used for
face-to-face points, and the caller supplies the N2F tributary area (the
N2F contract embeds it in `normal_penalty`, so `ContactBlock::area` is
`None`). Mortar/tied blocks without scalar weights are rejected.

### Tests (`tests/explicit.rs`, `tests/face_contact.rs`)

* `critom_matches_calcstabletimeinccont` — `alpha=0 -> 1.96`, `alpha=-0.05`.
* `contact_spring_stable_increment_matches_source_formula` — N2F/F2F
  `springfac`, master mean / slave sum vs mean, `/2` mass halving, zero-side
  fallback, both-zero => `None`, invalid options.
* `contact12_like_springs_scale_stiffness_and_select_the_user_dt` — contact12
  parameters (`K=1e7`, `A≈4.4e-3`, `m≈5e-11`, `dtset=1e-8`): two springs,
  `mscalmethod 0 -> 2`, scale `<1`, same factor applied to normal stiffness
  and stick slope (`effective_normal_stiffness`,
  `effective_stick_slope`), reduced spring recovers
  `scaling_target = dtset/0.8`, `dtcont = min_raw*0.8`, automatic increment
  selection returns `dtset = 1e-8`, and `dtcont`/upper clamp behavior.
* `scaling_inactive_and_mscalmethod_transitions` — `0/1/2/3` transitions,
  individually unscaled springs above target, `None` springs, `1e10`
  divergence error.
* `contact_block_spring_stable_increment_uses_block_weights_and_area` —
  evaluated face-to-face blocks transformed to master/slave masses and
  matched against the direct formula.

## 2. Automatic increment and preserved final increment

`nonlingeo.c` lines 2015–2031 selects the contact-limited explicit step:

```text
dtmin = min(dtvol, dtcont)
if dtmin > tmax*tper: dtmin = tmax*tper
else if dtmin < dtset: dtmin = dtset
dtime = dtmin
```

API `select_explicit_increment(dt_volume, dt_contact, dtset, max_increment)`
reproduces this directly.

`nonlingeo.c` lines 3748–3766 appends a **zero-size increment** at the end
of a face-to-face penalty step when `1 - theta - dtheta <= 1e-6` and the
pressure ratio printed by `negativepressure.f` is below `-0.05`:

```text
negpres = 1; theta = 1 - 1e-6; dtheta = 1e-6
```

This is why `contact12.dat.ref` has increments 100 and 101 both at the end
time (`0.1000000E-05 = 1.0e-6`), i.e. the 7 extra DAT/FRD lines. The new
helper

```rust
pub fn explicit_increment_times(
    dt: f64, period: f64, append_zero_size_increment: bool,
) -> Result<Vec<f64>, ExplicitContactError>;
```

builds the uniform schedule (integer-ratio tolerance `1e-9`, final partial
increment clamped to `period`) and, with the flag, appends the repeated end
time. Test `explicit_schedule_keeps_the_final_pressure_increment` checks
`contact12` `1e-8/1e-6 -> 100` steps and `101` with the flag, plus a partial
last step `[3, 6, 9, 10]`.

### Hook for `dynamic.rs` (not edited)

1. At every contact evaluation (or when the active contact-element count /
   contact set changes, `nonlingeo.c` line 2009), obtain explicit nodal
   masses `max_j adb(nactdof(j,node))` (the dynamic driver's modal/lumped
   nodal mass) and call `ccx_contact::contact_block_spring_stable_increment`
   for each active penalty block (or the direct function from spring
   data). Pass the N2F tributary area and `alpha`.
2. Call `scale_contact_springs(&stable, &ContactScalingOptions::new(dtset, mscalmethod))`.
   Use `result.smscale` to scale both `normal_penalty` and
   `tangential_penalty` of the contact spring (and storage of per-spring
   scale for output/next step), set `mscalmethod = result.mscalmethod`, and
   select `dt` with `select_explicit_increment(dtvol, result.dtcont, result.dtset, max_increment)`.
3. Replace the local `uniform_times` schedule with
   `explicit_increment_times(dt, period, append_zero_size)` where
   `append_zero_size` is true when the face-to-face output pressure ratio is
   `< -0.05` at the end (the pressure-ratio computation belongs to the
   solver/output side). `contact12` then gets the final 101st increment.
4. Currently the driver only calls `contact_stable_increment` for `dt`; it
   neither computes `smscale` nor scales the penalties, and `uniform_times`
   collapses the final increment. Consequently `contact12` remains
   `703/710` DAT and `663/669` FRD in the current tree (`70.55 %` /
   `2898.3 %` with the concurrent solver changes, still fail).

## 3. `contact18` explicit N2F review (friction / energy)

`contact18` is not a massless deck: step 1 is a static `TYPE=NODE TO SURFACE`
contact with `LINEAR K=1e7, tension=0.1`, `*FRICTION 1e10, 1e5`; step 2 is
`*DYNAMIC, EXPLICIT 1e-8, 2e-6` with a lateral `*CLOAD` on node 13 and
`*EL PRINT ELSE,ELKE,ENER`, `*CONTACT PRINT CELS`.

Source behaviour and ownership:

* **Normal law (`springforc_n2f.f` lines 293–330).** In the explicit
  `nmethod==4` linear branch the source uses the arctan-smoothed pressure
  with `eps = elcon(1)*pi/xk` (`elcon(1)` is the tension field from
  `*SURFACE BEHAVIOR`, `xk = K*smscale`) and computes the exact potential
  energy `senergy`. The static branch uses the same arctan form. The
  current solver `contact.rs::contact_law` sets `smoothing = false` and does
  not pass `behavior.tension` into `ContactOptions`; `ContactOptions::smoothing`
  currently uses `eps = 1e-3 * max_gap`, not `tension*pi/K`. This is a
  solver hook (needs a tension-specific epsilon or a new smooth-law option);
  the static `contact18` displacement already matches after the
  `mean_slave_area` fix in backlog 12 (~0.006 %).
* **Friction (`springforc_n2f.f` lines 418–423).** Stick slope is
  `xk = elcon(7)*springarea(1)*smscale`; the radial return state is
  `xstateini` per integration point. `ccx-contact`'s node-to-surface radial
  return matches the Coulomb stick/slip branch, and after the tributary-area
  fix the solver uses `stick_slope*area` = `1e5*0.01 = 1e3`; when explicit
  contact scaling activates, the same `smscale` from section 1 must multiply
  it (`effective_stick_slope`). No friction-state defect was found in
  `ccx-contact`.
* **Energy and output.** `springforc_n2f.f` explicit branch accumulates
  normal `senergy`, stick shear energy `dftrial*dte/2`, and slip plastic
  work `dg*dfshear`; `massless.c`'s separate friction-energy formula does
  not apply to this penalty N2F deck. The `contact18.dat.ref` blocks
  `internal energy (element, energy)`, `kinetic energy (elem, energy)`
  (`ELSE`/`ELKE`) and `contact spring energy (slave node,energy)` (`CELS`)
  are not emitted by the current `ccx-io` DAT writer, and no per-element
  kinetic energy is carried in `ccx_model::ElementResult`; this is a
  `ccx-io`/solver output hook, not a contact-law issue.
* **Explicit step.** The remaining dynamic `contact18` error (FRD `FORC`
  line 236 = `149.8 %`, DAT `47/42` lines currently) comes from the
  explicit N2F step/time integration path in `dynamic.rs` (increment count
  differs from the reference 296 increments / contact-limited `dt`) plus
  the missing energy output; the static contact response and N2F tributary
  areas are correct.

Recommended solver hooks for `contact18`: (a) pass `behavior.tension` and
the source `eps = tension*pi/K` to the N2F pressure/energy law, (b)
integrate the new scaling API into explicit contact force evaluation, (c)
emit `ELSE`/`ELKE`/`CELS` blocks in `ccx-io`.

## 4. Validation and before/after

`cargo test -p ccx-contact`: **98 passed, 0 failed**
(15 lib + 22 contact + 5 explicit + 32 face_contact + 7 large_sliding +
6 massless + 11 thermal).

`cargo clippy --all-targets -p ccx-contact`: clean (only pre-existing
workspace-manifest unused-dependency warnings).

`cargo test -p ccx-cli`: **28/28 golden**, all CLI tests green.

`cargo test -p ccx-solver --test api`: 13 passed. `cargo test -p ccx-solver`
fails in the foreign test helper `dynamic.rs:2014` (`explicit_history`
takes 16 arguments, called with 14 after the concurrent solver changes);
not edited here. `cargo build -p ccx-cli`: green.

Deck regression with the current binary:

| deck | result |
|---|---|
| `contact3`, `contact4`, `contact5`, `contact6` | **PASS** |
| `contact15`, `contact15lin` | **PASS** |
| `contact16`, `contact17`, `contact19` | **PASS** |
| `contact12` | FAIL unchanged `703/710` DAT, `663/669` FRD (`70.55 %` / `2898.3 %`; new scaling API not wired into `dynamic.rs`) |
| `contact18` | FAIL static matches; DAT `47/42`, FRD `149.8 %` dynamic (solver step/energy output) |

No tolerance was relaxed; no changes outside `ccx-contact` plus this report.
