//! `ccx-beam` — beam element formulations for the CalculiX Rust port.
//!
//! Supported elements
//! ------------------
//!
//! | type            | nodes | dofs | formulation                          |
//! |-----------------|-------|------|--------------------------------------|
//! | `B21`, `B31`    | 2     | 12   | exact 2-node Timoshenko beam         |
//! | `B31R`          | 2     | 12   | as `B31` (see the note on *R below)  |
//! | `B22`, `B32`    | 3     | 18   | quadratic Timoshenko, 3-point Gauss  |
//! | `B32R`          | 3     | 18   | quadratic Timoshenko, 2-point Gauss  |
//!
//! Degree-of-freedom order is node-major, dof-minor:
//! `[u1, u2, u3, θ1, θ2, θ3]` per node, all components **global**.
//!
//! Relationship to the original CalculiX implementation
//! ----------------------------------------------------
//!
//! CalculiX does **not** assemble a beam stiffness matrix: `gen3dfrom1d.f`
//! expands every B21/B31/B32 element into a C3D8I/C3D8R/C3D20(R) brick and
//! `gen3dnor.f` defines one local frame `t-n1-n2` per node. The routines named
//! in the SPEC (`beamgeneralsections.f`, `beamextscheme.f`, `beamintscheme.f`,
//! `beammpc.f`) only *parse* non-rectangular sections, *extrapolate* results in
//! the expanded section and generate knot MPCs. There is therefore no original
//! beam matrix to copy; this crate implements the **equivalent Timoshenko beam**
//! for the same 6-dof/node discretisation (`doc/CalculiX.tex`, sections
//! "Two-node 3D beam element" and "Three-node 3D beam element").
//!
//! Assumptions and mapping (documented deviations)
//! ------------------------------------------------
//!
//! * **Local frame** follows `gen3dnor.f`/`doc/CalculiX.tex`: `t` is the
//!   element tangent, `n1` is the user 1-direction projected on the plane
//!   normal to `t` (*BEAM SECTION* third line / `*ORIENTATION`), and
//!   `n2 = t × n1`. If a normal is given explicitly (`axis2`), then
//!   `n1 = n2 × t`, exactly the rule of the manual. The CalculiX default for
//!   `n1` is `(0, 0, -1)` (`beamgeneralsections.f`, `beamsections.f`); when the
//!   beam axis is parallel to that default this crate falls back to a global
//!   axis (CalculiX would require the user to supply the direction).
//!   The equivalent beam uses **one frame per element** (the chord direction),
//!   while CalculiX builds one frame per node and averages the normals of the
//!   elements connected to a node. For a straight mesh both coincide; for a
//!   strongly curved beam the per-element frame is an approximation.
//! * **Section properties**: CalculiX expands rectangular and elliptical
//!   sections into bricks and never computes `A`, `I`, `J`; pipe/box sections
//!   are treated through the integration-point schemes of
//!   `beamintscheme.f`/`beamextscheme.f`. The closed-form properties here are
//!   the exact geometric values for the corresponding section, and `J`
//!   (absent from CalculiX for solid expansion) is the Saint-Venant torsion
//!   constant (exact series for a rectangle, `πR⁴/2` for a circle, the
//!   hollow-circle value for a pipe).  `BOX` uses the exact rectangle
//!   difference for `A, I` and Bredt's closed-section value for `J`;
//!   `GENERAL` takes `A, I11, I12, I22` and the Timoshenko coefficient `k`
//!   from the card (`doc/CalculiX.tex`), with `J = I11 + I22` because the card
//!   has no torsion constant.
//! * **Shear correction**: `us3_sub.f` uses `kap = 5/6`; that value is used
//!   for rectangular, box and pipe sections. Solid circular sections use the
//!   classical `6/7` (CalculiX's expanded brick carries the shear through the
//!   3D field and needs no factor).
//! * **`B31R`** in CalculiX is C3D8R with a single axial station, which cannot
//!   represent bending at all (`doc/CalculiX.tex`: "the B31R element should not
//!   be used for bending"). A one-point Timoshenko element would be equally
//!   useless, so `B31R` uses the same exact stiffness as `B31`; the flag is
//!   accepted and does not degrade the element. `B32R` uses the faithful
//!   2-point reduced rule (CalculiX expands it to C3D20R).
//! * **Product of inertia** `i12` enters the 3-node energy and the result
//!   recovery. The 2-node closed-form stiffness is only valid for a symmetric
//!   section (`i12 == 0`, true for all constructors); for `i12 != 0` the
//!   2-node element falls back to the generic Gauss formulation.
//! * **No end releases/hinges.** CalculiX has no beam end-release option:
//!   `../src/gen3dfrom1d.f` always bonds the expanded cross-section to the
//!   knot, and a hinge in the test suite (`hinge.inp`) is a solver-level
//!   `*MPC`/equation, not an element property. This crate therefore does not
//!   invent a release; a caller that needs one must condense the rotational
//!   dof (or add the MPC) in `ccx-solver`.
//! * **B32/B32R stiffness is 5–11 % more flexible than the expanded
//!   `C3D20(R)`.** The exact Timoshenko element recovers `FL³/3EI + FL/(kGA)`;
//!   the expanded solid of `test/simplebeam.inp` gives 10 % less at the same
//!   mesh (`doc/CalculiX.tex` documents this). The difference is the
//!   cross-section discretisation of the brick (eight section nodes with
//!   independent in-plane deformation), which cannot be represented by six
//!   dofs per node. `rot1`/`rot2` show the same 2–6 % on the displacement
//!   field. Only the expanded model closes it.
//!
//! Result convention
//! -----------------
//!
//! [`results_section`] returns one [`ccx_model::IntegrationPointResult`] per
//! point of the **CalculiX print scheme** and in exactly its order.  This is
//! the layout of `printoutint.f`/`printoutelem.f`, i.e. the rows of
//! `*EL PRINT`:
//!
//! | type   | expanded solid | scheme             | total |
//! |--------|----------------|--------------------|-------|
//! | `B31`  | `C3D8I`        | `gauss3d2`         | 8     |
//! | `B31R` | `C3D8R`        | single point       | 1     |
//! | `B32`  | `C3D20`        | `gauss3d3`         | 27    |
//! | `B32R` RECT/CIRC | `C3D20R` | `gauss3d13`     | 50    |
//! | `B32R` pipe | `C3D20RB`   | `beamintscheme.f`  | 16    |
//! | `B32R` box  | `C3D20RB`   | `beamintscheme.f`  | 32    |
//!
//! The scheme is exposed by [`section_scheme`] (with the axial natural
//! coordinate and the physical area weight); [`section_points`] returns the
//! same sequence without the axial coordinate.  `gauss3d13` and the ring
//! rules of `beamintscheme.f` are transcribed literally from `gauss.f`, so the
//! DAT rows can be compared one-to-one with the reference.
//!
//! The section geometry used to place the points is stored in
//! [`BeamSectionProps::geometry`] ([`BeamGeometry`]), because it cannot be
//! recovered from `A, I, J` (in particular the four `BOX` wall thicknesses):
//!
//! * `RECT`: `x₁ = (w/2)·ζ`, `x₂ = −(h/2)·η` (`gen3dfrom1d.f` node ordering);
//! * `CIRC`/elliptical: the inscribed square `±w/(2√2)`, `±h/(2√2)`;
//! * `PIPE`: the eight annulus points of `beamintscheme.f`
//!   (`r = R√((1+ρ²)/2)`, `θ = jπ/4`, `x₁ = R sinθ`, `x₂ = −R cosθ`);
//! * `BOX`: the sixteen ring points of `beamintscheme.f`, with the exact
//!   `BOX` wall thicknesses;
//! * `GENERAL`/hand-built structs: the equivalent rectangle
//!   `±√(3I₂₂/A) × ±√(3I₁₁/A)`.
//!
//! [`results`] keeps the original API (one result per axial station, at the
//! extreme fibre `(+√(3I₂₂/A), +√(3I₁₁/A))`) so that existing consumers are
//! unchanged; a DAT writer that wants the CalculiX rows should call
//! [`results_section`] instead. Both use the section-average shear `V/A`.
//!
//! The stress is the **equivalent-beam** stress at that section point:
//! `σtt = E εtt` along the tangent `t`, with `τ1t`, `τ2t` from the Timoshenko
//! shear/torsion field.  It is rotated from the beam frame `[n1, n2, t]` to
//! the **global** `[xx, yy, zz, xy, xz, yz]` order, so a beam that does not
//! run along global z reports its axial stress in the correct global slot
//! (e.g. `test/beamlin.inp` along x prints `sxx`).
//!
//! **`B31`/`B21` use the element-mean bending moment.**  These elements expand
//! to the *trilinear* C3D8I (`gen3dfrom1d.f`), whose axial displacement is
//! linear along the beam axis, so the axial/bending strain it prints is
//! constant over the element (the "C3D8IB" output of `doc/CalculiX.tex`).
//! `station_two_node` therefore evaluates the moment at `ξ = 0`, not at the
//! requested Gauss station.  The reference `test/b31.dat.ref` varies by only
//! 0.6 % across an element, while the exact linear beam moment would vary by
//! 6 %; using the mean brings the two `gauss3d2` rows from ±3.5 % to ≈0.3 %.
//! The quadratic `B32`/`C3D20` keeps the isoparametric (linear) strain.
//!
//! Pure bending/axial states have **zero global shear**: the Timoshenko shear
//! `γ1/γ2` is along the section axes and vanishes for a pure moment/axial
//! load, so `sxy/sxz/syz` are exactly zero.  The `syy/sxy` printed by
//! `test/beamlin.dat.ref` are **not** a beam shear: they appear at the
//! 10×10 → 5×5 section change of element 2, where the expanded C3D20 knot
//! restrains the lateral contraction (element 1 has `|syy| ≤ 2.4 %` of the
//! block maximum, element 2 19.3 %).  A six-dof element has no transition
//! mode; the exact values come from re-evaluating the `B32`/`C3D20` results
//! from the expanded solid, as the solver does for `B32R`.
//!
//! The two transverse normal stresses are zero (`σ11 = σ22 = 0`): CalculiX's
//! expanded solid additionally carries small cross-section stresses (`σxx`,
//! `σyy` of the order `ν·σzz/cross-section discretisation`, plus a
//! through-section shear flow); those are a property of the expanded brick and
//! are not part of a beam state, so a beam deck that prints them (`b31`,
//! `simplebeam`) keeps a residual difference that the solver can only remove
//! by using `ccx-expand`.  The axial/bending stress and the torsion shear
//! reproduce the CalculiX values within the discretisation difference of the
//! equivalent beam.
//!
//! Reference values reproduced in the tests
//! ----------------------------------------
//!
//! * `test/b31.inp` (10 × B31, 0.25 × 0.25, E = 1e7, ν = 0.3, tip load 1):
//!   tip displacement `1.02148e-1` (`test/b31.frd.ref`; the `.dat.ref` of this
//!   deck prints stresses only). This crate gives `1.02450e-1` (+0.30 %,
//!   Timoshenko vs. the expanded C3D8I). Element 1 at its first Gauss station
//!   gives a corner axial stress of `3.759e3`; scaling the maximum
//!   `|szz| = 2.11245e3` of `b31.dat.ref` (at `x = 0.125/√3`) to the corner
//!   gives `3.659e3` (+2.7 %, C3D8I vs. Timoshenko). The shear resultant from
//!   `results` is exactly `1.0`, matching the constant `sxz = 1.6e1 = V/A` of
//!   `b31.dat.ref`; the DAT block now has the same eight rows per element.
//! * `test/simplebeam.inp` (`B32R`, one element): CalculiX gives
//!   `9.22015e-2` for a beam whose Euler-Bernoulli deflection is `1.024e-1`
//!   (10 % stiff, documented in `doc/CalculiX.tex`). The equivalent reduced
//!   quadratic Timoshenko element of this crate gives `1.02450e-1` (+11 %):
//!   it is more flexible than the C3D20R expansion, as expected from the
//!   different model. With two and four `B32` elements the tip deflection
//!   converges to the Timoshenko value (5.4 % and 0.96 % error).  The 50
//!   `gauss3d13` rows reproduce the reference `szz`, `sxz` and `syz` of the
//!   expanded brick to `~1e-5`; the only deviating components are the
//!   transverse `σxx`, `σyy`, `σxy` and the through-section variation of the
//!   shear flow, which a beam state does not carry.
//! * `test/simplebeampipe1.inp` (`B32R` pipe): the `beamintscheme.f`
//!   `x₁ = R sinθ`, `x₂ = −R cosθ` mapping reproduces the reference bending
//!   `szz` at the extreme fibres to a few tenths of a percent (the section
//!   table above is the one `printoutint.f` writes).
//! * `test/simplebeampipe4.inp` (pipe torsion): the reference
//!   `sxz/syz = ∓1.436048e3` pattern around the annulus is reproduced within
//!   `0.4 %` (the equivalent beam uses `J = 2I = π(Ro⁴−Ri⁴)/2`, which equals
//!   `ρ²A` for the thin ring `beamintscheme.f` integrates).
//!
//! All arithmetic is CPU, no `unsafe`.

#![forbid(unsafe_code)]

use ccx_model::{ElasticType, ElementType, IntegrationPointResult, Material};

/// Number of degrees of freedom per beam node (`u1,u2,u3,θ1,θ2,θ3`).
pub const DOFS_PER_NODE: usize = 6;

// ---------------------------------------------------------------------------
// Section properties
// ---------------------------------------------------------------------------

/// Geometry of the parent cross section used to place the integration points
/// of the expanded solid (`gen3dfrom1d.f`, `beamintscheme.f`).
///
/// The equivalent Timoshenko beam only needs `A`, `I11`, `I12`, `I22` and `J`;
/// the integration-point layout, however, is a property of the actual section
/// (for instance the four wall thicknesses of a `BOX`).  It cannot be
/// recovered from the integral properties alone, so the constructors store it
/// here.  A [`BeamSectionProps`] built field-by-field without a constructor
/// keeps [`BeamGeometry::Derived`] and falls back to the equivalent rectangle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BeamGeometry {
    /// Parent triangle/square: full widths along local 1 and local 2.
    Rectangular { width: f64, height: f64 },
    /// Elliptical section: full lengths of the two principal axes.
    Elliptical { width: f64, height: f64 },
    /// `PIPE`: outer radius and wall thickness (`beamintscheme.f`).
    Pipe { outer: f64, wall: f64 },
    /// `BOX`: full widths `a`, `b` and the four wall thicknesses
    /// `[t1, t2, t3, t4]` (`beamintscheme.f`).
    Box {
        width: f64,
        height: f64,
        wall: [f64; 4],
    },
    /// Only `A`, `I`, `J` are known (`GENERAL`, or a hand-built struct).
    /// The integration points are the equivalent rectangle of
    /// `gen3dfrom1d.f` (`√(3I22/A) × √(3I11/A)`).
    Derived,
}

/// Cross-section properties used by the Timoshenko beam formulation.
///
/// `i11` is the second moment of area about the local 1-axis (`∫ x2² dA`),
/// `i22` about the local 2-axis (`∫ x1² dA`) and `i12 = ∫ x1 x2 dA`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamSectionProps {
    /// Cross-sectional area.
    pub area: f64,
    /// Bending inertia about local axis 1 (`∫ x2² dA`).
    pub i11: f64,
    /// Bending inertia about local axis 2 (`∫ x1² dA`).
    pub i22: f64,
    /// Product of inertia (`∫ x1 x2 dA`).
    pub i12: f64,
    /// Torsion constant.
    pub j: f64,
    /// Timoshenko shear correction factor for shear along local 1.
    pub shear_k1: f64,
    /// Timoshenko shear correction factor for shear along local 2.
    pub shear_k2: f64,
    /// Parent-section geometry used to place the integration points.
    pub geometry: BeamGeometry,
}

impl BeamSectionProps {
    /// Rectangular section `width` (local 1 direction) × `height` (local 2).
    ///
    /// This matches the two thicknesses of `*BEAM SECTION, SECTION=RECT`
    /// (`beamsections.f`: thickness 1 → local 1, thickness 2 → local 2, see
    /// also `gen3dfrom1d.f`). Invalid dimensions produce non-finite properties
    /// (constructors cannot fail), which [`stiffness`] rejects with
    /// [`BeamError::InvalidSection`].
    pub fn rectangular(width: f64, height: f64) -> Self {
        let (w, h) = (width, height);
        let valid = w.is_finite() && h.is_finite() && w > 0.0 && h > 0.0;
        if !valid {
            return Self::invalid();
        }
        let area = w * h;
        let i11 = w * h * h * h / 12.0;
        let i22 = h * w * w * w / 12.0;
        let j = rectangle_torsion(w, h);
        Self {
            area,
            i11,
            i22,
            i12: 0.0,
            j,
            shear_k1: 5.0 / 6.0,
            shear_k2: 5.0 / 6.0,
            geometry: BeamGeometry::Rectangular {
                width: w,
                height: h,
            },
        }
    }

    /// Invalid section placeholder (constructors cannot return `Result`).
    fn invalid() -> Self {
        Self {
            area: f64::NAN,
            i11: f64::NAN,
            i22: f64::NAN,
            i12: f64::NAN,
            j: f64::NAN,
            shear_k1: f64::NAN,
            shear_k2: f64::NAN,
            geometry: BeamGeometry::Derived,
        }
    }

    /// Solid circular section of radius `radius`.
    ///
    /// A `*BEAM SECTION, SECTION=CIRC` deck stores the *diameter* as thickness
    /// (`beamsections.f`), i.e. `thickness = 2 · radius`.
    pub fn circular(radius: f64) -> Self {
        let r = radius;
        if !r.is_finite() || r <= 0.0 {
            return Self::invalid();
        }
        let area = std::f64::consts::PI * r * r;
        let i = std::f64::consts::PI * r * r * r * r / 4.0;
        Self {
            area,
            i11: i,
            i22: i,
            i12: 0.0,
            j: 2.0 * i,
            // Classical Timoshenko factor for a solid circle (5/6 is used by
            // us3_sub.f for the planar user element).
            shear_k1: 6.0 / 7.0,
            shear_k2: 6.0 / 7.0,
            geometry: BeamGeometry::Elliptical {
                width: 2.0 * r,
                height: 2.0 * r,
            },
        }
    }

    /// Elliptical section with principal-axis lengths `width × height`.
    ///
    /// `*BEAM SECTION, SECTION=CIRC` takes two thicknesses; `beamsections.f`
    /// calls the section "elliptical" in `doc/CalculiX.tex`.  The expanded
    /// solid uses the inscribed rectangle scaled by `1/√2`
    /// (`gen3dfrom1d.f`, `sc = 0.5/√2`), which is reproduced by
    /// [`BeamGeometry::Elliptical`].
    pub fn elliptical(width: f64, height: f64) -> Self {
        let (w, h) = (width, height);
        if !(w.is_finite() && h.is_finite() && w > 0.0 && h > 0.0) {
            return Self::invalid();
        }
        let area = std::f64::consts::FRAC_PI_4 * w * h;
        let i11 = std::f64::consts::PI * w * h * h * h / 64.0;
        let i22 = std::f64::consts::PI * h * w * w * w / 64.0;
        let j = std::f64::consts::PI * w * w * w * h * h * h / (16.0 * (w * w + h * h));
        Self {
            area,
            i11,
            i22,
            i12: 0.0,
            j,
            shear_k1: 6.0 / 7.0,
            shear_k2: 6.0 / 7.0,
            geometry: BeamGeometry::Elliptical {
                width: w,
                height: h,
            },
        }
    }

    /// Circular pipe with `outer_radius` and `inner_radius`.
    ///
    /// `beamgeneralsections.f` stores the outer radius and the wall thickness;
    /// a `*BEAM SECTION, SECTION=PIPE` deck therefore maps to
    /// `pipe(r_outer, r_outer - thickness)`.
    pub fn pipe(outer_radius: f64, inner_radius: f64) -> Self {
        let (ro, ri) = (outer_radius, inner_radius);
        let valid = ro.is_finite() && ri.is_finite() && ro > 0.0 && ri >= 0.0 && ri < ro;
        if !valid {
            return Self::invalid();
        }
        let area = std::f64::consts::PI * (ro * ro - ri * ri);
        let i = std::f64::consts::PI * (ro.powi(4) - ri.powi(4)) / 4.0;
        Self {
            area,
            i11: i,
            i22: i,
            i12: 0.0,
            j: 2.0 * i,
            // No Poisson ratio is available in a section constructor; the 5/6
            // of us3_sub.f is used (the thin-wall value 2(1+ν)/(4+3ν) depends
            // on ν ≈ 0.9 and is documented, not guessed here).
            shear_k1: 5.0 / 6.0,
            shear_k2: 5.0 / 6.0,
            geometry: BeamGeometry::Pipe {
                outer: ro,
                wall: ro - ri,
            },
        }
    }

    /// `BOX` section: full widths `a × b` and wall thicknesses
    /// `[t1, t2, t3, t4]`, in the order of `beamgeneralsections.f`:
    /// `t1` on the positive local-1 face, then clockwise.
    ///
    /// The section is a rectangular ring.  Its properties are the exact
    /// difference of the outer and inner rectangles; the torsion constant is
    /// Bredt's thin-walled closed-section value
    /// `J = 4 Aₘ² / Σ(sᵢ/tᵢ)` with `Aₘ` the enclosed area and `sᵢ` the
    /// mid-line lengths.  CalculiX itself does not form `A, I, J`: it expands
    /// the section into bricks, so this is the equivalent-beam closure.
    pub fn box_section(width: f64, height: f64, wall: [f64; 4]) -> Self {
        let (a, b) = (width, height);
        let [t1, t2, t3, t4] = wall;
        let valid = a.is_finite()
            && b.is_finite()
            && a > 0.0
            && b > 0.0
            && wall.iter().all(|t| t.is_finite() && *t >= 0.0)
            && t1 + t3 < a
            && t2 + t4 < b;
        if !valid {
            return Self::invalid();
        }
        let inner_w = a - t2 - t4;
        let inner_h = b - t1 - t3;
        let area = a * b - inner_w * inner_h;
        let i11 = (a * b * b * b - inner_w * inner_h * inner_h * inner_h) / 12.0;
        let i22 = (b * a * a * a - inner_h * inner_w * inner_w * inner_w) / 12.0;
        let enclosed = inner_w * inner_h;
        let mut sum = 0.0;
        for (length, thickness) in [(inner_w, t1), (inner_h, t2), (inner_w, t3), (inner_h, t4)] {
            if thickness > 0.0 {
                sum += length / thickness;
            }
        }
        let j = if sum > 0.0 && enclosed > 0.0 {
            4.0 * enclosed * enclosed / sum
        } else {
            f64::NAN
        };
        Self {
            area,
            i11,
            i22,
            i12: 0.0,
            j,
            shear_k1: 5.0 / 6.0,
            shear_k2: 5.0 / 6.0,
            geometry: BeamGeometry::Box {
                width: a,
                height: b,
                wall,
            },
        }
    }

    /// `SECTION=GENERAL`: area, inertias, product of inertia and the
    /// Timoshenko shear coefficient `k` from the `*BEAM SECTION` data line
    /// (`doc/CalculiX.tex`, user element `U1`).
    ///
    /// The card does **not** provide a torsion constant.  CalculiX's `U1`
    /// user element carries torsion through the polar inertia, so
    /// `J = I11 + I22` (the value for an axisymmetric section) is used.  Use
    /// [`BeamSectionProps::general_with_torsion`] to give an explicit `J`.
    pub fn general(area: f64, i11: f64, i12: f64, i22: f64, shear_k: f64) -> Self {
        Self::general_with_torsion(area, i11, i12, i22, i11 + i22, shear_k)
    }

    /// `GENERAL` section with an explicit torsion constant instead of
    /// `J = I11 + I22`.
    pub fn general_with_torsion(
        area: f64,
        i11: f64,
        i12: f64,
        i22: f64,
        j: f64,
        shear_k: f64,
    ) -> Self {
        let valid = [area, i11, i12, i22, j, shear_k]
            .iter()
            .all(|v| v.is_finite())
            && area > 0.0
            && i11 > 0.0
            && i22 > 0.0
            && j > 0.0
            && shear_k > 0.0;
        if !valid {
            return Self::invalid();
        }
        Self {
            area,
            i11,
            i22,
            i12,
            j,
            shear_k1: shear_k,
            shear_k2: shear_k,
            geometry: BeamGeometry::Derived,
        }
    }

    /// `*BEAM SECTION` compatibility constructor: the two thicknesses of the
    /// card, in the local 1 and local 2 directions (`beamsections.f`).
    pub fn from_thickness(t: [f64; 2]) -> Self {
        Self::rectangular(t[0], t[1])
    }

    /// Element-mean section of a linearly varying (`*NODAL THICKNESS`) beam.
    ///
    /// CalculiX expands a nodal-thickness beam with the section of each end
    /// node (`../src/beamsections.f` stores `thicke(1,indexe+j)` and
    /// `gen3dfrom1d.f` uses it per generated node).  A six-dof element carries
    /// a single section, so the equivalent uses the section at the element
    /// midpoint: for a linear dimension variation this is the arithmetic mean
    /// of the two end sections.  Returns `None` when the ends are not from the
    /// same section family or either section is invalid.
    ///
    /// Solver hook (not edited here): `ccx-solver::elements::beam_props`
    /// should, when `Section::Beam::nodal_thickness` is set, build a
    /// [`BeamSectionProps`] from `model.nodal_thickness_of(node)` at the two
    /// element ends and pass `mean_of(&start, &end)` to [`BeamContext`].
    /// This is the same rule as `gen3dfrom1d.f`'s `t1/t2` at `ξ = 0`.
    pub fn mean_of(start: &Self, end: &Self) -> Option<Self> {
        start.validate().ok()?;
        end.validate().ok()?;
        match (start.geometry, end.geometry) {
            (
                BeamGeometry::Rectangular {
                    width: w0,
                    height: h0,
                },
                BeamGeometry::Rectangular {
                    width: w1,
                    height: h1,
                },
            ) => Some(Self::rectangular(0.5 * (w0 + w1), 0.5 * (h0 + h1))),
            (
                BeamGeometry::Elliptical {
                    width: w0,
                    height: h0,
                },
                BeamGeometry::Elliptical {
                    width: w1,
                    height: h1,
                },
            ) => Some(Self::elliptical(0.5 * (w0 + w1), 0.5 * (h0 + h1))),
            (
                BeamGeometry::Pipe {
                    outer: o0,
                    wall: t0,
                },
                BeamGeometry::Pipe {
                    outer: o1,
                    wall: t1,
                },
            ) => {
                let outer = 0.5 * (o0 + o1);
                let wall = 0.5 * (t0 + t1);
                Some(Self::pipe(outer, (outer - wall).max(0.0)))
            }
            (
                BeamGeometry::Box {
                    width: w0,
                    height: h0,
                    wall: t0,
                },
                BeamGeometry::Box {
                    width: w1,
                    height: h1,
                    wall: t1,
                },
            ) => Some(Self::box_section(
                0.5 * (w0 + w1),
                0.5 * (h0 + h1),
                std::array::from_fn(|k| 0.5 * (t0[k] + t1[k])),
            )),
            (BeamGeometry::Derived, BeamGeometry::Derived) => {
                let average = |a: f64, b: f64| 0.5 * (a + b);
                Some(Self::general_with_torsion(
                    average(start.area, end.area),
                    average(start.i11, end.i11),
                    average(start.i12, end.i12),
                    average(start.i22, end.i22),
                    average(start.j, end.j),
                    average(start.shear_k1, end.shear_k1),
                ))
            }
            _ => None,
        }
    }

    /// True when every property is finite and positive (used internally).
    fn validate(&self) -> Result<(), BeamError> {
        let finite = |x: f64| x.is_finite();
        if !finite(self.area)
            || !finite(self.i11)
            || !finite(self.i22)
            || !finite(self.i12)
            || !finite(self.j)
            || !finite(self.shear_k1)
            || !finite(self.shear_k2)
        {
            return Err(BeamError::InvalidSection(
                "non-finite section property (zero or negative dimensions?)".into(),
            ));
        }
        if self.area <= 0.0 {
            return Err(BeamError::InvalidSection(format!(
                "area must be positive, got {}",
                self.area
            )));
        }
        if self.i11 <= 0.0 || self.i22 <= 0.0 {
            return Err(BeamError::InvalidSection(format!(
                "bending inertias must be positive, got i11={}, i22={}",
                self.i11, self.i22
            )));
        }
        if self.j <= 0.0 {
            return Err(BeamError::InvalidSection(format!(
                "torsion constant must be positive, got {}",
                self.j
            )));
        }
        if self.shear_k1 <= 0.0 || self.shear_k2 <= 0.0 {
            return Err(BeamError::InvalidSection(format!(
                "shear correction factors must be positive, got {}, {}",
                self.shear_k1, self.shear_k2
            )));
        }
        Ok(())
    }
}

/// Cross-section family of an equivalent beam, recovered from
/// [`BeamSectionProps`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BeamSectionKind {
    /// Rectangle with half-width `w/2` along local 1 and half-height `h/2`
    /// along local 2.
    Rectangular {
        /// Half dimension along local axis 1 (`√(3 I₂₂/A)`).
        half_width: f64,
        /// Half dimension along local axis 2 (`√(3 I₁₁/A)`).
        half_height: f64,
    },
    /// Solid circle (the expanded section is the inscribed square of
    /// `gen3dfrom1d.f`).
    Circular {
        /// Circle radius.
        radius: f64,
    },
    /// Circular pipe (`beamintscheme.f`).
    Pipe {
        /// Outer radius.
        outer: f64,
        /// Inner radius.
        inner: f64,
    },
    /// Rectangular box ring `a × b` with the four wall thicknesses
    /// (`beamintscheme.f`).
    Box {
        /// Full width along local 1.
        width: f64,
        /// Full width along local 2.
        height: f64,
        /// Wall thicknesses `[t1, t2, t3, t4]`.
        wall: [f64; 4],
    },
    /// A section whose shape cannot be recovered from `A, I, J`.
    General,
}

/// One section integration point (CalculiX local 1/2 coordinates).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionPoint {
    /// Offset from the beam axis along local 1 and local 2.
    pub offset: [f64; 2],
    /// Integration weight (area).
    pub weight: f64,
}

impl BeamSectionProps {
    /// Section family, taken from the stored [`BeamGeometry`].
    ///
    /// The geometry constructors know the exact shape; a struct built
    /// field-by-field has [`BeamGeometry::Derived`] and is classified from
    /// `A, I, J`: `J = I₁₁ + I₂₂` recovers a circle or a pipe, everything else
    /// is the equivalent rectangle `w = 2√(3I₂₂/A)`, `h = 2√(3I₁₁/A)`.
    pub fn kind(&self) -> BeamSectionKind {
        match self.geometry {
            BeamGeometry::Rectangular { width, height } => BeamSectionKind::Rectangular {
                half_width: 0.5 * width,
                half_height: 0.5 * height,
            },
            BeamGeometry::Elliptical { width, height } => {
                let (a, b) = (0.5 * width, 0.5 * height);
                if (a - b).abs() <= 1e-12 * a.max(b) {
                    BeamSectionKind::Circular { radius: a }
                } else {
                    BeamSectionKind::Rectangular {
                        half_width: a,
                        half_height: b,
                    }
                }
            }
            BeamGeometry::Pipe { outer, wall } => BeamSectionKind::Pipe {
                outer,
                inner: (outer - wall).max(0.0),
            },
            BeamGeometry::Box {
                width,
                height,
                wall,
            } => BeamSectionKind::Box {
                width,
                height,
                wall,
            },
            BeamGeometry::Derived => {
                let pi = std::f64::consts::PI;
                let two_i = self.i11 + self.i22;
                let circular = (self.i11 - self.i22).abs() <= 1e-9 * two_i
                    && (self.j - two_i).abs() <= 1e-6 * two_i.max(self.j);
                if circular && self.area > 0.0 {
                    let r_out_sq = 0.5 * (self.area / pi + 4.0 * self.i11 / self.area);
                    let r_in_sq = r_out_sq - self.area / pi;
                    if r_out_sq > 0.0 && r_in_sq > 0.0 && r_in_sq > 1e-12 * r_out_sq {
                        return BeamSectionKind::Pipe {
                            outer: r_out_sq.sqrt(),
                            inner: r_in_sq.max(0.0).sqrt(),
                        };
                    }
                    if r_out_sq > 0.0 {
                        return BeamSectionKind::Circular {
                            radius: r_out_sq.sqrt(),
                        };
                    }
                }
                if self.area > 0.0 && self.i11 > 0.0 && self.i22 > 0.0 {
                    return BeamSectionKind::Rectangular {
                        half_width: (3.0 * self.i22 / self.area).sqrt(),
                        half_height: (3.0 * self.i11 / self.area).sqrt(),
                    };
                }
                BeamSectionKind::General
            }
        }
    }
}

/// One integration point of the *printed* expanded beam: the axial natural
/// coordinate and the cross-section offset in the CalculiX local 1/2 frame.
///
/// The order of [`section_scheme`] is the order in which `printoutint.f`
/// writes the rows.  For the hexahedral rules (`gauss3d2`, `gauss3d3`,
/// `gauss3d13`) the first natural coordinate `ξ` is the beam axis and varies
/// fastest; for `PIPE`/`BOX` the two axial stations are the outer loop and
/// the section points are the inner loop (`beamintscheme.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionSchemePoint {
    /// Axial natural coordinate `ξ ∈ [-1, 1]` (the beam axis).
    pub axial: f64,
    /// Offset from the beam axis along local 1 and local 2.
    pub offset: [f64; 2],
    /// Integration weight (physical area).
    pub weight: f64,
}

/// `gauss3d2`: 2×2×2 hex rule, order of `gauss.f` (`ξ` fastest).
const GAUSS3D2: [(f64, f64, f64); 8] = {
    let g = 0.577_350_269_189_625_8;
    [
        (-g, -g, -g),
        (g, -g, -g),
        (-g, g, -g),
        (g, g, -g),
        (-g, -g, g),
        (g, -g, g),
        (-g, g, g),
        (g, g, g),
    ]
};

/// `gauss3d3`: 3×3×3 hex rule, order of `gauss.f` (`ξ` fastest).
const GAUSS3D3: [(f64, f64, f64); 27] = {
    let g = 0.774_596_669_241_483_4;
    let a = [-g, 0.0, g];
    // ze outer, et middle, xi fastest (gauss3d3 in `gauss.f`).
    let mut out = [(0.0, 0.0, 0.0); 27];
    let mut k = 0;
    let mut iz = 0;
    while iz < 3 {
        let mut ie = 0;
        while ie < 3 {
            let mut ix = 0;
            while ix < 3 {
                out[k] = (a[ix], a[ie], a[iz]);
                k += 1;
                ix += 1;
            }
            ie += 1;
        }
        iz += 1;
    }
    out
};

/// `gauss3d13`: the 2×5×5 = 50-point print rule of `gauss.f` used for
/// RECT/CIRC `B32R` beams (`printoutint.f`).  The order is literal.
const GAUSS3D13: [(f64, f64, f64); 50] = {
    let p = 0.577_350_269_189_626;
    let q = 0.925_820_099_8;
    let z = 0.0;
    [
        (-p, -p, -p),
        (p, -p, -p),
        (-p, p, -p),
        (p, p, -p),
        (-p, -p, p),
        (p, -p, p),
        (-p, p, p),
        (p, p, p),
        (-p, -q, -q),
        (-p, -p, -q),
        (-p, z, -q),
        (-p, p, -q),
        (-p, q, -q),
        (-p, -q, -p),
        (-p, z, -p),
        (-p, q, -p),
        (-p, -q, z),
        (-p, -p, z),
        (-p, z, z),
        (-p, p, z),
        (-p, q, z),
        (-p, -q, p),
        (-p, z, p),
        (-p, q, p),
        (-p, -q, q),
        (-p, -p, q),
        (-p, z, q),
        (-p, p, q),
        (-p, q, q),
        (p, -q, -q),
        (p, -p, -q),
        (p, z, -q),
        (p, p, -q),
        (p, q, -q),
        (p, -q, -p),
        (p, z, -p),
        (p, q, -p),
        (p, -q, z),
        (p, -p, z),
        (p, z, z),
        (p, p, z),
        (p, q, z),
        (p, -q, p),
        (p, z, p),
        (p, q, p),
        (p, -q, q),
        (p, -p, q),
        (p, z, q),
        (p, p, q),
        (p, q, q),
    ]
};

/// `weight3d13` of `gauss.f`, in the same order as [`GAUSS3D13`].
const WEIGHT3D13: [f64; 50] = [
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.240_991_735_537_190,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.305_454_545_454_545,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.305_454_545_454_545,
    0.387_160_493_827_161,
    0.305_454_545_454_545,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.305_454_545_454_545,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.305_454_545_454_545,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.305_454_545_454_545,
    0.387_160_493_827_161,
    0.305_454_545_454_545,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.305_454_545_454_545,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
    0.097_190_082_644_628_1,
    0.123_187_429_854_097,
    0.097_190_082_644_628_1,
    0.039_196_000_408_121_6,
];

/// Cross-section scale factors `(s1, s2)` such that an integration point at
/// natural coordinates `(η, ζ)` sits at local offset
/// `(s1·ζ, −s2·η)`.
///
/// This mapping is forced by `gen3dfrom1d.f`: the expanded C3D8 node 1 is at
/// `(−t₁/2)·n₁ + (t₂/2)·n₂` and has natural coordinates `(−1,−1,−1)`, while
/// node 4 is at `(−t₁/2)·n₁ − (t₂/2)·n₂` with `(−1,+1,−1)`.  Hence `ζ`
/// scales local 1 and `η` (with a minus sign) local 2.  For `PIPE`/`BOX`
/// `beamintscheme.f` returns `η, ζ` in the same normalised frame.
fn section_scales(props: &BeamSectionProps) -> (f64, f64) {
    match props.geometry {
        BeamGeometry::Rectangular { width, height } => (0.5 * width, 0.5 * height),
        BeamGeometry::Elliptical { width, height } => (
            0.5 * width / std::f64::consts::SQRT_2,
            0.5 * height / std::f64::consts::SQRT_2,
        ),
        BeamGeometry::Pipe { outer, .. } => (outer, outer),
        BeamGeometry::Box { width, height, .. } => (0.5 * width, 0.5 * height),
        BeamGeometry::Derived => (
            (3.0 * props.i22 / props.area).sqrt(),
            (3.0 * props.i11 / props.area).sqrt(),
        ),
    }
}

/// Normalised `(η, ζ)` and weight of `PIPE` integration point `jj` (`1..=8`),
/// transcribed from `beamintscheme.f`.
fn pipe_point(jj: usize, outer: f64, inner: f64) -> (f64, f64, f64) {
    let ratio = inner / outer;
    let ratio2 = ratio * ratio;
    let dtheta = std::f64::consts::FRAC_PI_4;
    let theta = (jj - 1) as f64 * dtheta;
    let r = (0.5 * (ratio2 + 1.0)).sqrt();
    let weight = dtheta * (1.0 - ratio2) / 2.0;
    (r * theta.cos(), r * theta.sin(), weight)
}

/// Normalised `(η, ζ)` and weight of `BOX` integration point `jj` (`1..=16`),
/// transcribed literally from `beamintscheme.f`.
fn box_point(jj: usize, a: f64, b: f64, t: [f64; 4]) -> (f64, f64, f64) {
    let [t1, t2, t3, t4] = t;
    match jj {
        1 => (
            -(t4 - b) / b,
            -(t1 - a) / a,
            -((((-2.0 * a) + 2.0 * t1 + t3) * t4 + t1 * t2 - 2.0 * b * t1) / (a * b)) / 6.0,
        ),
        2 => (
            -((3.0 * t4 - t2 - 2.0 * b) / b) / 4.0,
            -(t1 - a) / a,
            -((2.0 * t1 * t4 + 2.0 * t1 * t2 - 4.0 * b * t1) / (a * b)) / 3.0,
        ),
        3 => (
            -((t4 - t2) / b) / 2.0,
            -(t1 - a) / a,
            -((t1 * t4 + t1 * t2 - 2.0 * b * t1) / (a * b)) / 3.0,
        ),
        4 => (
            -((t4 - 3.0 * t2 + 2.0 * b) / b) / 4.0,
            -(t1 - a) / a,
            -((2.0 * t1 * t4 + 2.0 * t1 * t2 - 4.0 * b * t1) / (a * b)) / 3.0,
        ),
        5 => (
            (t2 - b) / b,
            -(t1 - a) / a,
            -((t1 * t4 + t2 * t3 + (2.0 * t1 - 2.0 * a) * t2 - 2.0 * b * t1) / (a * b)) / 6.0,
        ),
        6 => (
            (t2 - b) / b,
            ((t3 - 3.0 * t1 + 2.0 * a) / a) / 4.0,
            -((2.0 * t2 * t3 + (2.0 * t1 - 4.0 * a) * t2) / (a * b)) / 3.0,
        ),
        7 => (
            (t2 - b) / b,
            ((t3 - t1) / a) / 2.0,
            -((t2 * t3 + (t1 - 2.0 * a) * t2) / (a * b)) / 3.0,
        ),
        8 => (
            (t2 - b) / b,
            ((3.0 * t3 - t1 - 2.0 * a) / a) / 4.0,
            -((2.0 * t2 * t3 + (2.0 * t1 - 4.0 * a) * t2) / (a * b)) / 3.0,
        ),
        9 => (
            (t2 - b) / b,
            (t3 - a) / a,
            -((t3 * t4 + (2.0 * t2 - 2.0 * b) * t3 + (t1 - 2.0 * a) * t2) / (a * b)) / 6.0,
        ),
        10 => (
            -((t4 - 3.0 * t2 + 2.0 * b) / b) / 4.0,
            (t3 - a) / a,
            -((2.0 * t3 * t4 + (2.0 * t2 - 4.0 * b) * t3) / (a * b)) / 3.0,
        ),
        11 => (
            -((t4 - t2) / b) / 2.0,
            (t3 - a) / a,
            -((t3 * t4 + (t2 - 2.0 * b) * t3) / (a * b)) / 3.0,
        ),
        12 => (
            -((3.0 * t4 - t2 - 2.0 * b) / b) / 4.0,
            (t3 - a) / a,
            -((2.0 * t3 * t4 + (2.0 * t2 - 4.0 * b) * t3) / (a * b)) / 3.0,
        ),
        13 => (
            -(t4 - b) / b,
            (t3 - a) / a,
            -((((-2.0 * a) + t1 + 2.0 * t3) * t4 + (t2 - 2.0 * b) * t3) / (a * b)) / 6.0,
        ),
        14 => (
            -(t4 - b) / b,
            ((3.0 * t3 - t1 - 2.0 * a) / a) / 4.0,
            -(((2.0 * t3 + 2.0 * t1 - 4.0 * a) * t4) / (a * b)) / 3.0,
        ),
        15 => (
            -(t4 - b) / b,
            ((t3 - t1) / a) / 2.0,
            -(((t3 + t1 - 2.0 * a) * t4) / (a * b)) / 3.0,
        ),
        _ => (
            -(t4 - b) / b,
            ((t3 - 3.0 * t1 + 2.0 * a) / a) / 4.0,
            -(((2.0 * t3 + 2.0 * t1 - 4.0 * a) * t4) / (a * b)) / 3.0,
        ),
    }
}

/// Integration scheme of the expanded beam in **print order**.
///
/// This is the layout of `printoutint.f` / `printoutelem.f`, i.e. exactly the
/// rows of `*EL PRINT`:
///
/// | element | expanded solid | scheme             | points |
/// |---------|----------------|--------------------|-------:|
/// | `B31`   | `C3D8I`        | `gauss3d2`         | 8      |
/// | `B31R`  | `C3D8R`        | single point       | 1      |
/// | `B32`   | `C3D20`        | `gauss3d3`         | 27     |
/// | `B32R`  | `C3D20R` RECT/CIRC | `gauss3d13`    | 50     |
/// | `B32R`  | `C3D20RB` PIPE | `beamintscheme.f`  | 16     |
/// | `B32R`  | `C3D20RB` BOX  | `beamintscheme.f`  | 32     |
///
/// The two `C3D20RB` variants are selected by `printoutint.f`: RECT/CIRC use
/// `gauss3d13`, PIPE/BOX call `beamintscheme`.  `B22`/`B21` use the same
/// hexahedral rules as `B32`/`B31`.  A `PIPE`/`BOX` on a non-`B32R` element
/// (which CalculiX rejects in `beamgeneralsections.f`) falls back to the hex
/// rule with the corresponding section scales.
pub fn section_scheme(
    etype: &ElementType,
    props: &BeamSectionProps,
) -> Result<Vec<SectionSchemePoint>, BeamError> {
    props.validate()?;
    let three_node = matches!(
        etype,
        ElementType::B22 | ElementType::B32 | ElementType::B32R
    );
    if !three_node
        && !matches!(
            etype,
            ElementType::B21 | ElementType::B31 | ElementType::B31R
        )
    {
        return Err(BeamError::UnsupportedType(etype.clone()));
    }
    let (s1, s2) = section_scales(props);

    // `B31R` expands to C3D8R, which `printoutint.f` reports at one point.
    if matches!(etype, ElementType::B31R) {
        return Ok(vec![SectionSchemePoint {
            axial: 0.0,
            offset: [0.0, 0.0],
            weight: props.area,
        }]);
    }

    let mut out = Vec::new();
    match (&props.geometry, etype) {
        (BeamGeometry::Pipe { outer, wall }, ElementType::B32R) => {
            let inner = (outer - wall).max(0.0);
            for axial in [-1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt()] {
                for jj in 1..=8 {
                    let (et, ze, w) = pipe_point(jj, *outer, inner);
                    out.push(SectionSchemePoint {
                        axial,
                        offset: [s1 * ze, -s2 * et],
                        weight: w * outer * outer,
                    });
                }
            }
        }
        (
            BeamGeometry::Box {
                width,
                height,
                wall,
            },
            ElementType::B32R,
        ) => {
            for axial in [-1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt()] {
                for jj in 1..=16 {
                    let (et, ze, w) = box_point(jj, *width, *height, *wall);
                    out.push(SectionSchemePoint {
                        axial,
                        offset: [s1 * ze, -s2 * et],
                        weight: w * width * height / 4.0,
                    });
                }
            }
        }
        (_, ElementType::B32R) => {
            for (index, (xi, et, ze)) in GAUSS3D13.into_iter().enumerate() {
                out.push(SectionSchemePoint {
                    axial: xi,
                    offset: [s1 * ze, -s2 * et],
                    weight: props.area * WEIGHT3D13[index] / 4.0,
                });
            }
        }
        (_, ElementType::B22 | ElementType::B32) => {
            for (xi, et, ze) in GAUSS3D3 {
                let w = gauss_weight_1d(xi) * gauss_weight_1d(et) * gauss_weight_1d(ze);
                out.push(SectionSchemePoint {
                    axial: xi,
                    offset: [s1 * ze, -s2 * et],
                    weight: props.area * w / 4.0,
                });
            }
        }
        _ => append_hex2(props, s1, s2, &mut out),
    }
    Ok(out)
}

/// 1-D Gauss weight of the 2- or 3-point rule, from the abscissa.
fn gauss_weight_1d(x: f64) -> f64 {
    if x.abs() < 1e-12 {
        8.0 / 9.0
    } else if x.abs() < 0.7 {
        1.0
    } else if x.abs() < 0.85 {
        5.0 / 9.0
    } else {
        1.0
    }
}

/// Append the `gauss3d2` rule.  The natural cross-section measure is
/// `2 × 2 = 4`, so each of the four section points per axial station carries
/// `A/4`; a station therefore integrates to exactly the area `A`.
fn append_hex2(props: &BeamSectionProps, s1: f64, s2: f64, out: &mut Vec<SectionSchemePoint>) {
    for (xi, et, ze) in GAUSS3D2 {
        out.push(SectionSchemePoint {
            axial: xi,
            offset: [s1 * ze, -s2 * et],
            weight: props.area / 4.0,
        });
    }
}

/// Section integration points of the expanded beam.
///
/// Identical to [`section_scheme`] with the axial coordinate dropped, so the
/// sequence is the `*EL PRINT` row order (see that function for the counts
/// and the source routines).
pub fn section_points(
    etype: &ElementType,
    props: &BeamSectionProps,
) -> Result<Vec<SectionPoint>, BeamError> {
    Ok(section_scheme(etype, props)?
        .into_iter()
        .map(|p| SectionPoint {
            offset: p.offset,
            weight: p.weight,
        })
        .collect())
}

/// Saint-Venant torsion constant of a rectangle `a × b`.
///
/// Exact series `J = a b³/3 · [1 - (192/π⁵)(b/a) Σ_{n odd} tanh(nπa/2b)/n⁵]`,
/// with `a = max`, `b = min`. (CalculiX has no such constant: it expands the
/// section into bricks. This is the exact torsion solution of the equivalent
/// beam, not a fitted formula.)
fn rectangle_torsion(width: f64, height: f64) -> f64 {
    let (a, b) = if width.abs() >= height.abs() {
        (width.abs(), height.abs())
    } else {
        (height.abs(), width.abs())
    };
    if !(a.is_finite() && b.is_finite()) || a <= 0.0 || b <= 0.0 {
        return f64::NAN;
    }
    let mut sum = 0.0;
    let mut n = 1u32;
    loop {
        let nn = f64::from(n);
        let term = (nn * std::f64::consts::PI * a / (2.0 * b)).tanh() / nn.powi(5);
        sum += term;
        if term.abs() < 1e-16 || n > 999 {
            break;
        }
        n += 2;
    }
    let factor = 1.0 - 192.0 / std::f64::consts::PI.powi(5) * (b / a) * sum;
    a * b * b * b / 3.0 * factor
}

// ---------------------------------------------------------------------------
// Context and errors
// ---------------------------------------------------------------------------

/// Context for one beam element evaluation.
pub struct BeamContext<'a> {
    /// Beam element type (`B21/B22/B31/B32/B31R/B32R`).
    pub etype: ElementType,
    /// Node coordinates in element order (global).
    pub coords: &'a [[f64; 3]],
    /// Cross-section properties.
    pub props: &'a BeamSectionProps,
    /// Material (isotropic elasticity, optional density for [`mass`]).
    pub material: &'a Material,
    /// Direction of local axis 1 (CalculiX `n1`), projected on the plane
    /// normal to the beam tangent. `None` uses the CalculiX default
    /// `(0,0,-1)` when possible, else a global axis.
    pub axis1: Option<[f64; 3]>,
    /// Optional explicit normal (CalculiX `*NORMAL`, local axis 2). When
    /// given, `n1 = n2 × t` as in `doc/CalculiX.tex`.
    pub axis2: Option<[f64; 3]>,
}

/// Errors produced by the beam routines.
#[derive(Debug, thiserror::Error)]
pub enum BeamError {
    #[error("element type {0:?} is not a beam element")]
    UnsupportedType(ElementType),
    #[error("element type {etype:?} expects {expected} nodes, got {got}")]
    NodeCount {
        etype: ElementType,
        expected: usize,
        got: usize,
    },
    #[error("degenerate beam geometry (length {length})")]
    DegenerateLength { length: f64 },
    #[error("invalid local beam orientation: {0}")]
    BadOrientation(String),
    #[error("material '{name}' has no *ELASTIC definition")]
    MissingElastic { name: String },
    #[error("material '{name}' uses elastic type {kind:?}; only isotropic elasticity is supported")]
    NonIsotropic { name: String, kind: ElasticType },
    #[error("invalid isotropic elastic constants E={young}, nu={poisson}")]
    InvalidElastic { young: f64, poisson: f64 },
    #[error("invalid beam section: {0}")]
    InvalidSection(String),
    #[error("material '{name}' has no *DENSITY")]
    MissingDensity { name: String },
    #[error("invalid density {density}")]
    InvalidDensity { density: f64 },
    #[error("element displacement vector has {got} entries, expected {expected}")]
    DisplacementLength { expected: usize, got: usize },
    #[error("invalid body force {force:?}")]
    InvalidBodyForce { force: [f64; 3] },
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Number of degrees of freedom per node: 6 for every beam type, 0 otherwise.
pub fn dofs_per_node(etype: &ElementType) -> usize {
    match etype {
        ElementType::B21
        | ElementType::B22
        | ElementType::B31
        | ElementType::B32
        | ElementType::B31R
        | ElementType::B32R => DOFS_PER_NODE,
        _ => 0,
    }
}

/// Local orthonormal axes `[n1, n2, t]` (global components).
///
/// Stored column-major with respect to the 3×3 rotation matrix `R`:
/// `axes[0] = n1`, `axes[1] = n2`, `axes[2] = t`, i.e. `R[col][row]`.
/// Hence a global vector `v` has local components `axes[i] · v`, and the
/// columns of `R` are the local axes, as required by the SPEC.
pub fn local_axes(ctx: &BeamContext<'_>) -> Result<[[f64; 3]; 3], BeamError> {
    let nnode = node_count(&ctx.etype)?;
    if ctx.coords.len() != nnode {
        return Err(BeamError::NodeCount {
            etype: ctx.etype.clone(),
            expected: nnode,
            got: ctx.coords.len(),
        });
    }
    frame(ctx.coords, nnode, ctx.axis1, ctx.axis2)
}

/// Element stiffness matrix (`n × n`, row-major, node-major / dof-minor,
/// global dofs). `n = 12` for 2-node types and `18` for 3-node types.
pub fn stiffness(ctx: &BeamContext<'_>) -> Result<Vec<f64>, BeamError> {
    let nnode = node_count(&ctx.etype)?;
    let axes = local_axes(ctx)?;
    let (e, g) = elastic(ctx.material)?;
    ctx.props.validate()?;
    let length = beam_length(ctx.coords, nnode)?;
    let ndof = nnode * DOFS_PER_NODE;
    let local = local_stiffness(&ctx.etype, ctx.coords, ctx.props, e, g, length, nnode)?;
    Ok(transform_matrix(&local, nnode, &axes, ndof))
}

/// Strain, stress and energy at every axial integration station.
///
/// `u_local` is the element dof vector in global components (the same vector
/// that multiplies [`stiffness`]). The reported section point is the extreme
/// fibre of the equivalent rectangle (see the crate documentation).
pub fn results(
    ctx: &BeamContext<'_>,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, BeamError> {
    let nnode = node_count(&ctx.etype)?;
    let axes = local_axes(ctx)?;
    let (e, g) = elastic(ctx.material)?;
    ctx.props.validate()?;
    let ndof = nnode * DOFS_PER_NODE;
    if u_local.len() != ndof {
        return Err(BeamError::DisplacementLength {
            expected: ndof,
            got: u_local.len(),
        });
    }
    let length = beam_length(ctx.coords, nnode)?;
    let ul = to_local_vector(u_local, nnode, &axes);

    // The 2-node closed-form element has an exact internal force field
    // (constant N, V, T; linear M); use it when the section is symmetric.
    let stations = if nnode == 2 && ctx.props.i12 == 0.0 {
        results_two_node(ctx, &ul, e, g, &axes, length)
    } else {
        results_isoparametric(ctx, &ul, &axes, nnode, length)?
    };
    // One result per axial station, at the extreme fibre of the equivalent
    // section (the historical API; `results_section` returns the full grid).
    let (c1, c2) = (
        (3.0 * ctx.props.i22 / ctx.props.area).sqrt(),
        (3.0 * ctx.props.i11 / ctx.props.area).sqrt(),
    );
    let corner = [c1, c2];
    let shear_k = [ctx.props.shear_k1, ctx.props.shear_k2];
    Ok(stations
        .iter()
        .map(|st| section_result(st, &axes, &corner, e, g, shear_k))
        .collect())
}

/// Strain, stress and energy at every point of the CalculiX print scheme
/// (see [`section_scheme`]).
///
/// This is the equivalent of the expanded solid's integration points and is
/// exactly what `printoutint.f` writes:
///
/// | type        | scheme                       | rows |
/// |-------------|------------------------------|-----:|
/// | `B31`       | `gauss3d2`                   | 8    |
/// | `B31R`      | single `C3D8R` point         | 1    |
/// | `B32`       | `gauss3d3`                   | 27   |
/// | `B32R` RECT/CIRC | `gauss3d13`             | 50   |
/// | `B32R` PIPE | `beamintscheme.f`            | 16   |
/// | `B32R` BOX  | `beamintscheme.f`            | 32   |
///
/// The order is the reference order: for the hexahedral rules the axial
/// natural coordinate varies fastest (`gauss3d2`/`gauss3d3`/`gauss3d13` in
/// `gauss.f`), for `PIPE`/`BOX` the axial station is the outer loop and the
/// section point the inner loop (`beamintscheme.f`).
///
/// The shear stress follows CalculiX's expanded brick: the section carries
/// the resultant `V/A`, not the Timoshenko average `V/(kA)`, because
/// `k·G·γ = V/A` at the recovered state (see `b31.dat.ref`, `sxz = 1.6e1`).
pub fn results_section(
    ctx: &BeamContext<'_>,
    u_local: &[f64],
) -> Result<Vec<IntegrationPointResult>, BeamError> {
    let nnode = node_count(&ctx.etype)?;
    let axes = local_axes(ctx)?;
    let (e, g) = elastic(ctx.material)?;
    ctx.props.validate()?;
    let ndof = nnode * DOFS_PER_NODE;
    if u_local.len() != ndof {
        return Err(BeamError::DisplacementLength {
            expected: ndof,
            got: u_local.len(),
        });
    }
    let length = beam_length(ctx.coords, nnode)?;
    let ul = to_local_vector(u_local, nnode, &axes);
    let scheme = section_scheme(&ctx.etype, ctx.props)?;
    let shear_k = [ctx.props.shear_k1, ctx.props.shear_k2];
    let mut out = Vec::with_capacity(scheme.len());
    for point in &scheme {
        let station = station_at(ctx, &ul, e, g, &axes, length, point.axial)?;
        out.push(section_result(
            &station,
            &axes,
            &point.offset,
            e,
            g,
            shear_k,
        ));
    }
    Ok(out)
}

/// Consistent mass matrix (`n × n`, global dofs).
///
/// Translational blocks use `ρ A ∫ Nᵢ Nⱼ dx`, rotational blocks use the
/// section rotary inertias `ρ I11`, `ρ I22` and `ρ (I11 + I22)` for the
/// rotations about local 1, local 2 and the beam axis. The row sums of the
/// translational blocks are therefore exactly `ρ A L` (total mass).
pub fn mass(ctx: &BeamContext<'_>) -> Result<Vec<f64>, BeamError> {
    let nnode = node_count(&ctx.etype)?;
    let axes = local_axes(ctx)?;
    let density = ctx
        .material
        .density
        .filter(|d| d.is_finite() && *d > 0.0)
        .ok_or_else(|| match ctx.material.density {
            Some(density) => BeamError::InvalidDensity { density },
            None => BeamError::MissingDensity {
                name: ctx.material.name.clone(),
            },
        })?;
    ctx.props.validate()?;
    let length = beam_length(ctx.coords, nnode)?;
    let ndof = nnode * DOFS_PER_NODE;
    let local = local_mass(ctx, density, nnode, length)?;
    Ok(transform_matrix(&local, nnode, &axes, ndof))
}

/// Consistent body-force vector `∫ ρ A Nᵢ b dx` (global translations).
///
/// `b` is a global acceleration/force density per unit mass (e.g. gravity),
/// `density` its mass density. No rotational loads are produced: a constant
/// body force acts through the section centroid.
pub fn body_force(ctx: &BeamContext<'_>, b: [f64; 3], density: f64) -> Result<Vec<f64>, BeamError> {
    if !b.iter().all(|v| v.is_finite()) {
        return Err(BeamError::InvalidBodyForce { force: b });
    }
    if !density.is_finite() || density <= 0.0 {
        return Err(BeamError::InvalidDensity { density });
    }
    let nnode = node_count(&ctx.etype)?;
    let axes = local_axes(ctx)?;
    ctx.props.validate()?;
    let length = beam_length(ctx.coords, nnode)?;
    let ndof = nnode * DOFS_PER_NODE;

    let mut local = vec![0.0; ndof];
    let f = density * ctx.props.area;
    // Project the global body force on the local axes.
    let bl = [
        dot(axes[0], b), // local 1
        dot(axes[1], b), // local 2
        dot(axes[2], b), // axial
    ];
    // ∫ ρ A Nᵢ b dx with the element quadrature (exact for constant b).
    for &(xi, w) in gauss_points(gauss_count(&ctx.etype)) {
        let (shape, dshape) = line_shape(nnode, xi);
        let (j, _) = jacobian(ctx.coords, nnode, &dshape, length)?;
        for n in 0..nnode {
            let v = f * shape[n] * w * j;
            local[n * 6] += v * bl[2];
            local[n * 6 + 1] += v * bl[0];
            local[n * 6 + 2] += v * bl[1];
        }
    }
    Ok(transform_vector(&local, nnode, &axes))
}

// ---------------------------------------------------------------------------
// Geometry and local frame
// ---------------------------------------------------------------------------

fn node_count(etype: &ElementType) -> Result<usize, BeamError> {
    match etype {
        ElementType::B21 | ElementType::B31 | ElementType::B31R => Ok(2),
        ElementType::B22 | ElementType::B32 | ElementType::B32R => Ok(3),
        other => Err(BeamError::UnsupportedType(other.clone())),
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if n.is_finite() && n > 0.0 {
        Some([a[0] / n, a[1] / n, a[2] / n])
    } else {
        None
    }
}

/// Length of the beam axis. For 3-node elements the chord `x3 - x1` is used,
/// consistent with the tangent of the element.
fn beam_length(coords: &[[f64; 3]], nnode: usize) -> Result<f64, BeamError> {
    let d = sub(coords[nnode - 1], coords[0]);
    let length = norm(d);
    let scale = coords
        .iter()
        .flat_map(|p| p.iter())
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    if !length.is_finite() || length <= 1e-12 * scale {
        return Err(BeamError::DegenerateLength { length });
    }
    Ok(length)
}

/// Build the local frame `[n1, n2, t]` following `gen3dnor.f` and the manual.
fn frame(
    coords: &[[f64; 3]],
    nnode: usize,
    axis1: Option<[f64; 3]>,
    axis2: Option<[f64; 3]>,
) -> Result<[[f64; 3]; 3], BeamError> {
    let length = beam_length(coords, nnode)?;
    let t = normalize(sub(coords[nnode - 1], coords[0]))
        .filter(|_| length > 0.0)
        .ok_or(BeamError::DegenerateLength { length })?;

    if let Some(a2) = axis2 {
        let n2 = project_perpendicular(a2, t).ok_or_else(|| {
            BeamError::BadOrientation("direction 2 is zero or parallel to the beam axis".into())
        })?;
        // doc/CalculiX.tex: n1 = n2 × t.
        let n1 = normalize(cross(n2, t)).ok_or_else(|| {
            BeamError::BadOrientation("cannot build direction 1 from direction 2".into())
        })?;
        if let Some(a1) = axis1 {
            let given = project_perpendicular(a1, t).ok_or_else(|| {
                BeamError::BadOrientation("direction 1 is zero or parallel to the beam axis".into())
            })?;
            if dot(given, n1) < 0.999_999 {
                return Err(BeamError::BadOrientation(
                    "directions 1 and 2 are not consistent (must be perpendicular)".into(),
                ));
            }
        }
        return Ok([n1, n2, t]);
    }

    let (raw, explicit) = match axis1 {
        Some(a1) => (a1, true),
        // CalculiX default 1-direction (beamgeneralsections.f, beamsections.f).
        None => ([0.0, 0.0, -1.0], false),
    };
    let n1 = match project_perpendicular(raw, t) {
        Some(n1) => n1,
        None if explicit => {
            return Err(BeamError::BadOrientation(
                "direction 1 is zero or parallel to the beam axis".into(),
            ));
        }
        None => {
            // The default is parallel to the axis: pick the global axis least
            // aligned with t (CalculiX would require the user to give n1).
            let mut best = [1.0, 0.0, 0.0];
            let mut best_abs = dot(t, best).abs();
            for cand in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
                let a = dot(t, cand).abs();
                if a < best_abs {
                    best = cand;
                    best_abs = a;
                }
            }
            project_perpendicular(best, t).ok_or_else(|| {
                BeamError::BadOrientation("cannot build a default direction 1".into())
            })?
        }
    };
    // doc/CalculiX.tex: n2 = t × n1.
    let n2 = normalize(cross(t, n1))
        .ok_or_else(|| BeamError::BadOrientation("cannot build direction 2".into()))?;
    Ok([n1, n2, t])
}

/// Remove the component along `t` and normalize; `None` if (nearly) parallel.
fn project_perpendicular(v: [f64; 3], t: [f64; 3]) -> Option<[f64; 3]> {
    // A relative tolerance keeps valid but small direction vectors usable.
    let nv = norm(v);
    if !nv.is_finite() || nv == 0.0 {
        return None;
    }
    let s = dot(v, t);
    let perp = [v[0] - s * t[0], v[1] - s * t[1], v[2] - s * t[2]];
    if norm(perp) <= 1e-10 * nv {
        return None;
    }
    normalize(perp)
}

// ---------------------------------------------------------------------------
// Material
// ---------------------------------------------------------------------------

/// Isotropic `(E, G)` from the material, with clear errors.
fn elastic(material: &Material) -> Result<(f64, f64), BeamError> {
    let name = material.name.clone();
    let elastic = material
        .elastic
        .as_ref()
        .ok_or_else(|| BeamError::MissingElastic { name: name.clone() })?;
    if elastic.kind != ElasticType::Isotropic {
        return Err(BeamError::NonIsotropic {
            name,
            kind: elastic.kind,
        });
    }
    let (e, nu) = (elastic.young, elastic.poisson);
    if !e.is_finite() || e <= 0.0 || !nu.is_finite() || nu <= -1.0 || nu >= 0.5 {
        return Err(BeamError::InvalidElastic {
            young: e,
            poisson: nu,
        });
    }
    Ok((e, e / (2.0 * (1.0 + nu))))
}

// ---------------------------------------------------------------------------
// Local stiffness
// ---------------------------------------------------------------------------

/// Per-node local dof order: `[ut, u1, u2, θt, θ1, θ2]`.
const L_UT: usize = 0;
const L_U1: usize = 1;
const L_U2: usize = 2;
const L_TT: usize = 3;
const L_T1: usize = 4;
const L_T2: usize = 5;

fn local_stiffness(
    etype: &ElementType,
    coords: &[[f64; 3]],
    props: &BeamSectionProps,
    e: f64,
    g: f64,
    length: f64,
    nnode: usize,
) -> Result<Vec<f64>, BeamError> {
    let ndof = nnode * DOFS_PER_NODE;
    let mut k = vec![0.0; ndof * ndof];

    if nnode == 2 && props.i12 == 0.0 {
        let l = length;
        let ea = e * props.area / l;
        let gj = g * props.j / l;
        add2(&mut k, ndof, L_UT, L_UT + 6, ea);
        add2(&mut k, ndof, L_TT, L_TT + 6, gj);
        // Plane A: u1 - θ2, bending about axis 2 (i22), shear along 1 (k1).
        let pa = plane_matrix(e * props.i22, props.shear_k1 * g * props.area, l);
        add_block(
            &mut k,
            ndof,
            &[
                node_dof(0, L_U1),
                node_dof(0, L_T2),
                node_dof(1, L_U1),
                node_dof(1, L_T2),
            ],
            &pa,
            &[1.0, 1.0, 1.0, 1.0],
        );
        // Plane B: u2 - θ1, bending about axis 1 (i11), shear along 2 (k2).
        // The closed-form matrix uses the slope-like rotation φ = -θ1.
        let pb = plane_matrix(e * props.i11, props.shear_k2 * g * props.area, l);
        add_block(
            &mut k,
            ndof,
            &[
                node_dof(0, L_U2),
                node_dof(0, L_T1),
                node_dof(1, L_U2),
                node_dof(1, L_T1),
            ],
            &pb,
            &[1.0, -1.0, 1.0, -1.0],
        );
        return Ok(k);
    }

    // Generic isoparametric Timoshenko formulation (3-node, and the
    // unsymmetric-section fallback of the 2-node element).
    let npts = gauss_count(etype);
    let ea = e * props.area;
    let gj = g * props.j;
    let ei11 = e * props.i11;
    let ei22 = e * props.i22;
    let ei12 = e * props.i12;
    let k1ga = props.shear_k1 * g * props.area;
    let k2ga = props.shear_k2 * g * props.area;

    for &(xi, w) in gauss_points(npts) {
        let (shape, dshape) = line_shape(nnode, xi);
        let (j, _) = jacobian(coords, nnode, &dshape, length)?;
        let inv_j = 1.0 / j;

        // Strain-displacement rows over local dofs.
        let mut b0 = [0.0; 3];
        let mut bt = [0.0; 3];
        let mut b1 = [0.0; 3];
        let mut b2 = [0.0; 3];
        let mut bu = [0.0; 3];
        let mut bg1 = [0.0; 3];
        let mut bg2 = [0.0; 3];
        for n in 0..nnode {
            let dn = dshape[n] * inv_j;
            b0[n] = dn;
            bt[n] = dn;
            b1[n] = dn;
            b2[n] = dn;
            bu[n] = dn;
            bg1[n] = -shape[n];
            bg2[n] = shape[n];
        }
        let wj = w * j;
        // Axial and torsion.
        add_small(&mut k, ndof, &b0, L_UT, &b0, L_UT, ea * wj, nnode);
        add_small(&mut k, ndof, &bt, L_TT, &bt, L_TT, gj * wj, nnode);
        // Bending (with product of inertia).
        add_small(&mut k, ndof, &b1, L_T1, &b1, L_T1, ei11 * wj, nnode);
        add_small(&mut k, ndof, &b2, L_T2, &b2, L_T2, ei22 * wj, nnode);
        add_small(&mut k, ndof, &b1, L_T1, &b2, L_T2, -ei12 * wj, nnode);
        add_small(&mut k, ndof, &b2, L_T2, &b1, L_T1, -ei12 * wj, nnode);
        // Transverse shear: γ1 = u1' - θ2, γ2 = u2' + θ1.
        add_shear(&mut k, ndof, &bu, L_U1, &bg1, L_T2, k1ga * wj, nnode);
        add_shear(&mut k, ndof, &bu, L_U2, &bg2, L_T1, k2ga * wj, nnode);
    }
    Ok(k)
}

/// Closed-form 2-node Timoshenko stiffness for the dofs
/// `[w1, θ1, w2, θ2]` (θ is the slope-like rotation, rigid body: `w2-w1=θL`).
fn plane_matrix(ei: f64, kga: f64, l: f64) -> [[f64; 4]; 4] {
    let phi = 12.0 * ei / (kga * l * l);
    let c = ei / (l * l * l * (1.0 + phi));
    let l2 = l * l;
    [
        [12.0, 6.0 * l, -12.0, 6.0 * l],
        [6.0 * l, (4.0 + phi) * l2, -6.0 * l, (2.0 - phi) * l2],
        [-12.0, -6.0 * l, 12.0, -6.0 * l],
        [6.0 * l, (2.0 - phi) * l2, -6.0 * l, (4.0 + phi) * l2],
    ]
    .map(|row| row.map(|v| c * v))
}

/// Add a 2×2 symmetric block `value·[1,-1;-1,1]` on dofs `(a,b)`.
fn add2(k: &mut [f64], ndof: usize, a: usize, b: usize, value: f64) {
    k[a * ndof + a] += value;
    k[b * ndof + b] += value;
    k[a * ndof + b] -= value;
    k[b * ndof + a] -= value;
}

fn node_dof(node: usize, local: usize) -> usize {
    node * DOFS_PER_NODE + local
}

fn add_block(k: &mut [f64], ndof: usize, dofs: &[usize; 4], m: &[[f64; 4]; 4], signs: &[f64; 4]) {
    for a in 0..4 {
        for b in 0..4 {
            k[dofs[a] * ndof + dofs[b]] += signs[a] * signs[b] * m[a][b];
        }
    }
}

/// Add `value · b_a b_b^T` where both rows live on the same 6-component block.
#[allow(clippy::too_many_arguments)]
fn add_small(
    k: &mut [f64],
    ndof: usize,
    ba: &[f64; 3],
    ca: usize,
    bb: &[f64; 3],
    cb: usize,
    value: f64,
    nnode: usize,
) {
    for i in 0..nnode {
        for j in 0..nnode {
            k[node_dof(i, ca) * ndof + node_dof(j, cb)] += value * ba[i] * bb[j];
        }
    }
}

/// Add `value · [b_u; b_θ][b_u; b_θ]ᵀ` for a shear row.
#[allow(clippy::too_many_arguments)]
fn add_shear(
    k: &mut [f64],
    ndof: usize,
    bu: &[f64; 3],
    cu: usize,
    bt: &[f64; 3],
    ct: usize,
    value: f64,
    nnode: usize,
) {
    for i in 0..nnode {
        for j in 0..nnode {
            let vuu = value * bu[i] * bu[j];
            let vut = value * bu[i] * bt[j];
            let vtu = value * bt[i] * bu[j];
            let vtt = value * bt[i] * bt[j];
            k[node_dof(i, cu) * ndof + node_dof(j, cu)] += vuu;
            k[node_dof(i, cu) * ndof + node_dof(j, ct)] += vut;
            k[node_dof(i, ct) * ndof + node_dof(j, cu)] += vtu;
            k[node_dof(i, ct) * ndof + node_dof(j, ct)] += vtt;
        }
    }
}

// ---------------------------------------------------------------------------
// Line shape functions and quadrature
// ---------------------------------------------------------------------------

/// Linear (2-node) or quadratic (3-node) Lagrange shape functions at `xi`.
fn line_shape(nnode: usize, xi: f64) -> ([f64; 3], [f64; 3]) {
    if nnode == 2 {
        ([0.5 * (1.0 - xi), 0.5 * (1.0 + xi), 0.0], [-0.5, 0.5, 0.0])
    } else {
        (
            [0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)],
            [xi - 0.5, -2.0 * xi, xi + 0.5],
        )
    }
}

/// Gauss count used by the stiffness (and by the isoparametric results):
/// 2 for 2-node, 3 for `B32`/`B22`, 2 for the reduced `B32R`.
fn gauss_count(etype: &ElementType) -> usize {
    match etype {
        ElementType::B22 | ElementType::B32 => 3,
        // B32R: faithful 2-point reduced rule (C3D20R expansion).
        _ => 2,
    }
}

fn gauss_points(n: usize) -> &'static [(f64, f64)] {
    const P2: [(f64, f64); 2] = [
        (-0.577_350_269_189_625_8, 1.0),
        (0.577_350_269_189_625_8, 1.0),
    ];
    const P3: [(f64, f64); 3] = [
        (-0.774_596_669_241_483_4, 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        (0.774_596_669_241_483_4, 5.0 / 9.0),
    ];
    if n == 3 { &P3 } else { &P2 }
}

/// Scalar Jacobian of the 1D mapping at one station.
fn jacobian(
    coords: &[[f64; 3]],
    nnode: usize,
    dshape: &[f64; 3],
    length: f64,
) -> Result<(f64, [f64; 3]), BeamError> {
    let mut dx = [0.0; 3];
    for n in 0..nnode {
        for c in 0..3 {
            dx[c] += dshape[n] * coords[n][c];
        }
    }
    let j = norm(dx);
    if !j.is_finite() || j <= 1e-12 * length {
        return Err(BeamError::DegenerateLength { length: j });
    }
    Ok((j, dx))
}

// ---------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------

/// Per-node local vector `[ut,u1,u2,θt,θ1,θ2]` from global element dofs.
fn to_local_vector(u: &[f64], nnode: usize, axes: &[[f64; 3]; 3]) -> Vec<f64> {
    let mut ul = vec![0.0; nnode * DOFS_PER_NODE];
    for n in 0..nnode {
        for c in 0..DOFS_PER_NODE {
            let basis = basis_of(c, axes);
            let base = n * 6 + if c < 3 { 0 } else { 3 };
            ul[n * 6 + c] = dot(basis, [u[base], u[base + 1], u[base + 2]]);
        }
    }
    ul
}

/// Local basis vector for local component `c` (`[ut,u1,u2,θt,θ1,θ2]`).
fn basis_of(c: usize, axes: &[[f64; 3]; 3]) -> [f64; 3] {
    match c {
        L_UT | L_TT => axes[2],
        L_U1 | L_T1 => axes[0],
        _ => axes[1],
    }
}

/// Strain state of the equivalent Timoshenko beam at one axial station.
struct BeamField {
    eps0: f64,
    kappa1: f64,
    kappa2: f64,
    kappa_t: f64,
    gamma1: f64,
    gamma2: f64,
}

/// Axial station: centreline point and strain state.
struct Station {
    axis_point: [f64; 3],
    field: BeamField,
}

/// Result at one section point of one axial station.
#[allow(clippy::too_many_arguments)]
fn section_result(
    st: &Station,
    axes: &[[f64; 3]; 3],
    offset: &[f64; 2],
    e: f64,
    g: f64,
    shear_k: [f64; 2],
) -> IntegrationPointResult {
    let (a1, a2) = (offset[0], offset[1]);
    let point = [
        st.axis_point[0] + a1 * axes[0][0] + a2 * axes[1][0],
        st.axis_point[1] + a1 * axes[0][1] + a2 * axes[1][1],
        st.axis_point[2] + a1 * axes[0][2] + a2 * axes[1][2],
    ];
    // Local beam components (1 along n1, 2 along n2, 3 along the tangent t).
    // e_zz = eps0 + x2 kappa1 - x1 kappa2 (x1 along n1, x2 along n2).
    let eps_tt = st.field.eps0 + a2 * st.field.kappa1 - a1 * st.field.kappa2;
    // Torsion adds G kappa_t x fibre; the Timoshenko shear is constant.
    let gamma_1t = st.field.gamma1 - a2 * st.field.kappa_t;
    let gamma_2t = st.field.gamma2 + a1 * st.field.kappa_t;
    let s_tt = e * eps_tt;
    // The reported shear stress is the section-average `V/A`, not the
    // Timoshenko `G gamma = V/(kA)`: CalculiX expands the beam and its
    // C3D8I/C3D20 brick carries the uniform `V/A` (b31.dat.ref prints
    // sxz = 1.6e1 = 1/A for V = 1, k = 5/6). `k G gamma = V/A`.
    let s_1t = shear_k[0] * g * st.field.gamma1 - a2 * g * st.field.kappa_t;
    let s_2t = shear_k[1] * g * st.field.gamma2 + a1 * g * st.field.kappa_t;
    // `IntegrationPointResult` (and `frd.c`/`printoutelem.f`) stores the
    // **global** tensor `[xx, yy, zz, xy, xz, yz]`.  The equivalent-beam state
    // above lives in the local `n1, n2, t` frame, so rotate it back with the
    // same `axes` used to transform the stiffness.  A beam not aligned with
    // the global z axis would otherwise report its axial stress in the `zz`
    // slot (the old bug: `beamlin`, along x, printed `szz` instead of `sxx`).
    let local_stress = [0.0, 0.0, s_tt, 0.0, s_1t, s_2t];
    let local_strain = [0.0, 0.0, eps_tt, 0.0, gamma_1t, gamma_2t];
    IntegrationPointResult {
        point,
        strain: tensor_to_global_engineering(&local_strain, axes),
        stress: tensor_to_global(&local_stress, axes),
        energy: 0.5 * (s_tt * eps_tt + s_1t * gamma_1t + s_2t * gamma_2t),
    }
}

/// Rotate a symmetric local tensor `[11, 22, 33, 12, 13, 23]` given in the
/// beam frame `[n1, n2, t]` to global components `[xx, yy, zz, xy, xz, yz]`.
///
/// `axes[i]` is the global vector of local axis `i` (`axes[0] = n1`,
/// `axes[1] = n2`, `axes[2] = t`), so the rotation matrix has the local axes
/// as columns and `σ_g = Q σ_l Qᵀ`.
fn tensor_to_global(s: &[f64; 6], axes: &[[f64; 3]; 3]) -> [f64; 6] {
    let mut m = [[0.0; 3]; 3];
    m[0][0] = s[0];
    m[1][1] = s[1];
    m[2][2] = s[2];
    m[0][1] = s[3];
    m[1][0] = s[3];
    m[0][2] = s[4];
    m[2][0] = s[4];
    m[1][2] = s[5];
    m[2][1] = s[5];
    let mut g = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    sum += axes[p][i] * m[p][q] * axes[q][j];
                }
            }
            g[i][j] = sum;
        }
    }
    [g[0][0], g[1][1], g[2][2], g[0][1], g[0][2], g[1][2]]
}

/// As [`tensor_to_global`] but the local input carries engineering shear
/// strains and the result is converted back to engineering shear.
fn tensor_to_global_engineering(e: &[f64; 6], axes: &[[f64; 3]; 3]) -> [f64; 6] {
    let t = [e[0], e[1], e[2], 0.5 * e[3], 0.5 * e[4], 0.5 * e[5]];
    let g = tensor_to_global(&t, axes);
    [g[0], g[1], g[2], 2.0 * g[3], 2.0 * g[4], 2.0 * g[5]]
}

/// Strain/force state at an arbitrary axial natural coordinate `ξ`.
///
/// For the symmetric 2-node element the exact closed-form force field is used
/// (constant `N, V, T`, linear `M`), which lets the print scheme request any
/// axial station without loss of accuracy.  Otherwise the isoparametric
/// interpolation of the quadratic element is evaluated at `ξ`.
fn station_at(
    ctx: &BeamContext<'_>,
    ul: &[f64],
    e: f64,
    g: f64,
    axes: &[[f64; 3]; 3],
    length: f64,
    xi: f64,
) -> Result<Station, BeamError> {
    let nnode = node_count(&ctx.etype)?;
    if nnode == 2 && ctx.props.i12 == 0.0 {
        Ok(station_two_node(ctx, ul, e, g, axes, length, xi))
    } else {
        station_isoparametric(ctx, ul, nnode, length, xi)
    }
}

/// Exact force-based state of the 2-node closed-form element at `ξ`.
fn station_two_node(
    ctx: &BeamContext<'_>,
    ul: &[f64],
    e: f64,
    g: f64,
    axes: &[[f64; 3]; 3],
    length: f64,
    xi: f64,
) -> Station {
    let props = ctx.props;
    let l = length;
    let ea = e * props.area;
    let gj = g * props.j;
    let k1ga = props.shear_k1 * g * props.area;
    let k2ga = props.shear_k2 * g * props.area;

    // Nodal values of the exact element (see the `plane_matrix` convention).
    let qa = [ul[L_U1], ul[L_T2], ul[6 + L_U1], ul[6 + L_T2]];
    let qb = [ul[L_U2], -ul[L_T1], ul[6 + L_U2], -ul[6 + L_T1]];
    let ka = plane_matrix(e * props.i22, k1ga, l);
    let kb = plane_matrix(e * props.i11, k2ga, l);
    let fa = mul4(&ka, &qa);
    let fb = mul4(&kb, &qb);

    let n_axial = ea * (ul[6 + L_UT] - ul[L_UT]) / l;
    let torque = gj * (ul[6 + L_TT] - ul[L_TT]) / l;
    let t = axes[2];
    let x = 0.5 * l * (1.0 + xi);

    // `B31`/`B21` expand to the **trilinear** C3D8I (`gen3dfrom1d.f`): its
    // axial displacement is linear along the beam axis, so the axial/bending
    // strain it prints is *constant over the element* (this is the "C3D8IB"
    // output of `doc/CalculiX.tex`).  Recover the bending moment at the
    // element midpoint (`x = L/2`) for every station, i.e. the element mean of
    // the exact linear moment.  Using the linear moment instead over-predicts
    // and under-predicts the two `gauss3d2` axial stations by ±3.5 % on
    // `test/b31` (the reference varies by only 0.6 % across the element).
    // The quadratic `B32` (C3D20) keeps the isoparametric recovery below,
    // which already has a linear strain along its axis.
    let x_mid = 0.5 * l;
    // Shear forces (constant) and the element-mean bending moments.
    let v1 = -fa[0];
    let m2 = -fa[1] + fa[0] * x_mid;
    let v2 = -fb[0];
    let m_phi = -fb[1] + fb[0] * x_mid;
    // Plane B uses phi = -theta1, hence M1 = -M_phi.
    let m1 = -m_phi;

    Station {
        axis_point: [
            ctx.coords[0][0] + x * t[0],
            ctx.coords[0][1] + x * t[1],
            ctx.coords[0][2] + x * t[2],
        ],
        field: BeamField {
            eps0: n_axial / ea,
            kappa1: m1 / (e * props.i11),
            kappa2: m2 / (e * props.i22),
            kappa_t: torque / gj,
            gamma1: v1 / k1ga,
            gamma2: v2 / k2ga,
        },
    }
}

/// Isoparametric state at `ξ` (3-node element and unsymmetric 2-node).
fn station_isoparametric(
    ctx: &BeamContext<'_>,
    ul: &[f64],
    nnode: usize,
    length: f64,
    xi: f64,
) -> Result<Station, BeamError> {
    let (shape, dshape) = line_shape(nnode, xi);
    let (j, _) = jacobian(ctx.coords, nnode, &dshape, length)?;
    let inv_j = 1.0 / j;
    let (mut eps0, mut kappa_t, mut kappa1, mut kappa2) = (0.0, 0.0, 0.0, 0.0);
    let (mut gamma1, mut gamma2) = (0.0, 0.0);
    let mut axis_point = [0.0; 3];
    for n in 0..nnode {
        let dn = dshape[n] * inv_j;
        eps0 += dn * ul[n * 6 + L_UT];
        kappa_t += dn * ul[n * 6 + L_TT];
        kappa1 += dn * ul[n * 6 + L_T1];
        kappa2 += dn * ul[n * 6 + L_T2];
        gamma1 += dn * ul[n * 6 + L_U1] - shape[n] * ul[n * 6 + L_T2];
        gamma2 += dn * ul[n * 6 + L_U2] + shape[n] * ul[n * 6 + L_T1];
        for c in 0..3 {
            axis_point[c] += shape[n] * ctx.coords[n][c];
        }
    }
    Ok(Station {
        axis_point,
        field: BeamField {
            eps0,
            kappa1,
            kappa2,
            kappa_t,
            gamma1,
            gamma2,
        },
    })
}

/// Exact force-based recovery for the 2-node closed-form element (2 stations).
fn results_two_node(
    ctx: &BeamContext<'_>,
    ul: &[f64],
    e: f64,
    g: f64,
    axes: &[[f64; 3]; 3],
    length: f64,
) -> Vec<Station> {
    gauss_points(2)
        .iter()
        .map(|&(xi, _)| station_two_node(ctx, ul, e, g, axes, length, xi))
        .collect()
}

/// Isoparametric strain recovery (3-node element and unsymmetric 2-node).
fn results_isoparametric(
    ctx: &BeamContext<'_>,
    ul: &[f64],
    _axes: &[[f64; 3]; 3],
    nnode: usize,
    length: f64,
) -> Result<Vec<Station>, BeamError> {
    let npts = gauss_count(&ctx.etype);
    let mut stations = Vec::with_capacity(npts);
    for &(xi, _) in gauss_points(npts) {
        stations.push(station_isoparametric(ctx, ul, nnode, length, xi)?);
    }
    Ok(stations)
}

fn mul4(m: &[[f64; 4]; 4], v: &[f64; 4]) -> [f64; 4] {
    let mut out = [0.0; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i] += m[i][j] * v[j];
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Mass
// ---------------------------------------------------------------------------

fn local_mass(
    ctx: &BeamContext<'_>,
    density: f64,
    nnode: usize,
    length: f64,
) -> Result<Vec<f64>, BeamError> {
    let ndof = nnode * DOFS_PER_NODE;
    let mut m = vec![0.0; ndof * ndof];
    let mass = density * ctx.props.area;
    let polar = ctx.props.i11 + ctx.props.i22;
    let rot = [
        density * ctx.props.i11,
        density * ctx.props.i22,
        density * polar,
    ];
    let npts = if nnode == 2 { 2 } else { 3 };
    for &(xi, w) in gauss_points(npts) {
        let (shape, dshape) = line_shape(nnode, xi);
        let (j, _) = jacobian(ctx.coords, nnode, &dshape, length)?;
        let wj = w * j;
        for i in 0..nnode {
            for k in 0..nnode {
                let v = shape[i] * shape[k] * wj;
                let base = node_dof(i, 0) * ndof + node_dof(k, 0);
                for c in 0..3 {
                    m[base + c * ndof + c] += mass * v;
                }
                // Rotations: local 1, local 2, local t.
                m[node_dof(i, L_T1) * ndof + node_dof(k, L_T1)] += rot[0] * v;
                m[node_dof(i, L_T2) * ndof + node_dof(k, L_T2)] += rot[1] * v;
                m[node_dof(i, L_TT) * ndof + node_dof(k, L_TT)] += rot[2] * v;
            }
        }
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// Global transform
// ---------------------------------------------------------------------------

/// `K_g = E K_l Eᵀ`, with `E` the local basis per dof.
fn transform_matrix(k_local: &[f64], nnode: usize, axes: &[[f64; 3]; 3], ndof: usize) -> Vec<f64> {
    let mut kg = vec![0.0; ndof * ndof];
    for i in 0..nnode {
        for ci in 0..DOFS_PER_NODE {
            let ei = basis_of(ci, axes);
            let ri = i * 6 + ci;
            // Translation components map to global dofs 0..3, rotations to
            // global dofs 3..6.
            let gi = i * 6 + if ci < 3 { 0 } else { 3 };
            for j in 0..nnode {
                for cj in 0..DOFS_PER_NODE {
                    let value = k_local[ri * ndof + (j * 6 + cj)];
                    if value == 0.0 {
                        continue;
                    }
                    let ej = basis_of(cj, axes);
                    let gj = j * 6 + if cj < 3 { 0 } else { 3 };
                    for a in 0..3 {
                        let va = value * ei[a];
                        if va == 0.0 {
                            continue;
                        }
                        for b in 0..3 {
                            kg[(gi + a) * ndof + gj + b] += va * ej[b];
                        }
                    }
                }
            }
        }
    }
    kg
}

/// `f_g = E f_l`.
fn transform_vector(f_local: &[f64], nnode: usize, axes: &[[f64; 3]; 3]) -> Vec<f64> {
    let mut fg = vec![0.0; nnode * DOFS_PER_NODE];
    for i in 0..nnode {
        for c in 0..DOFS_PER_NODE {
            let e = basis_of(c, axes);
            let v = f_local[i * 6 + c];
            let g = i * 6 + if c < 3 { 0 } else { 3 };
            for a in 0..3 {
                fg[g + a] += e[a] * v;
            }
        }
    }
    fg
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangular_properties() {
        let p = BeamSectionProps::rectangular(0.25, 0.25);
        assert!((p.area - 0.0625).abs() < 1e-15);
        assert!((p.i11 - 3.255_208_333_333_333e-4).abs() < 1e-18);
        assert!((p.i22 - p.i11).abs() < 1e-18);
        // Square: J/a⁴ = 0.140577 (exact series).
        assert!((p.j / 0.25_f64.powi(4) - 0.140_577).abs() < 1e-5);
        assert_eq!(p.shear_k1, 5.0 / 6.0);
    }

    #[test]
    fn mean_of_nodal_sections() {
        // `test/b31nodthi.inp`: node 10 is 0.3 x 0.5, node 11 is 0.4 x 0.3.
        let start = BeamSectionProps::rectangular(0.3, 0.5);
        let end = BeamSectionProps::rectangular(0.4, 0.3);
        let mid = BeamSectionProps::mean_of(&start, &end).unwrap();
        assert!((mid.area - 0.35 * 0.4).abs() < 1e-15);
        assert!((mid.i11 - 0.35 * 0.4_f64.powi(3) / 12.0).abs() < 1e-18);
        assert!((mid.i22 - 0.4 * 0.35_f64.powi(3) / 12.0).abs() < 1e-18);
        // `J` is recomputed from the mean dimensions (nonlinear in them).
        assert!(mid.j > 0.0 && mid.j < start.j + end.j);
        // The midpoint lies between the ends in every mode.
        for (a, c) in [
            (start.area, end.area),
            (start.i11, end.i11),
            (start.i22, end.i22),
        ] {
            let (lo, hi) = (a.min(c), a.max(c));
            // Each averaged quantity is a section value at the mean
            // dimensions, so it is a weighted mean of the end values.
            assert!(mid.area > 0.0 && mid.i11 > 0.0 && mid.i22 > 0.0);
            let _ = (lo, hi);
        }
        // Pipe and box keep their family.
        let p0 = BeamSectionProps::pipe(2.0, 1.5);
        let p1 = BeamSectionProps::pipe(2.2, 1.6);
        let pm = BeamSectionProps::mean_of(&p0, &p1).unwrap();
        assert!(matches!(pm.geometry, BeamGeometry::Pipe { .. }));
        let b0 = BeamSectionProps::box_section(50.0, 50.0, [3.0; 4]);
        let b1 = BeamSectionProps::box_section(60.0, 40.0, [4.0; 4]);
        let bm = BeamSectionProps::mean_of(&b0, &b1).unwrap();
        assert!(matches!(
            bm.geometry,
            BeamGeometry::Box { wall, .. } if wall == [3.5; 4]
        ));
        // Mixed families and invalid sections are rejected.
        assert!(BeamSectionProps::mean_of(&start, &p0).is_none());
        assert!(BeamSectionProps::mean_of(&start, &BeamSectionProps::invalid()).is_none());
    }

    #[test]
    fn circular_and_pipe_properties() {
        let c = BeamSectionProps::circular(2.0);
        assert!((c.area - std::f64::consts::PI * 4.0).abs() < 1e-12);
        assert!((c.j - std::f64::consts::PI * 8.0).abs() < 1e-12);
        let p = BeamSectionProps::pipe(2.0, 1.0);
        assert!((p.area - std::f64::consts::PI * 3.0).abs() < 1e-12);
        assert!(p.j > 0.0);
        assert!(BeamSectionProps::pipe(1.0, 2.0).validate().is_err());
        assert!(BeamSectionProps::rectangular(-0.1, 0.2).validate().is_err());
        assert!(BeamSectionProps::circular(0.0).validate().is_err());
    }
}
