//! Public types of the cyclic symmetry module.

use crate::geometry;
use thiserror::Error;

/// Definition of a cyclic symmetry (`*CYCLIC SYMMETRY MODEL`).
///
/// The Fortran original stores exactly the same information in `cs(:)` and
/// `csab(:)` (see `src/cyclicsymmetrymodels.f`, lines 36-54 and 369-386):
///
/// | CalculiX              | here               |
/// |-----------------------|--------------------|
/// | `cs(1,mcs)` = `N=`    | [`Self::sectors`]  |
/// | `cs(6..8,mcs)`        | [`Self::axis_point`]|
/// | `cs(9..11,mcs)`       | [`Self::axis_point`] + [`Self::axis_dir`] |
/// | `tietol(1,itie)`      | [`Self::tolerance`] |
/// | `cs(15),cs(16,mcs)`   | derived from [`Self::angle_deg`] |
///
/// CalculiX always derives the sector angle from `N` (`2*pi/N`), but it
/// tolerates a value of `N` that does not divide 360 (fractional nodal
/// diameters, oversampling, cf. `doc/CalculiX.tex` §*CYCLIC SYMMETRY MODEL*),
/// which is why [`Self::angle_deg`] exists next to [`Self::sectors`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CyclicOptions {
    /// Number of sectors in 360° (`N` on the keyword card, `NPHYS` after
    /// defaulting; may be 1 for a full revolution). It is also the number of
    /// copies produced by [`crate::expand_to_full`] (CalculiX's `NGRAPH`).
    pub sectors: usize,
    /// Sector angle in degrees. A value that is not finite, zero or
    /// negative means "not given" and the CalculiX default `360/sectors`
    /// is used; see [`Self::sector_angle_deg`].
    pub angle_deg: f64,
    /// First point of the cyclic symmetry axis (`csab(1..3)`).
    pub axis_point: [f64; 3],
    /// Direction of the axis (from the first towards the second axis point,
    /// `csab(4..6)-csab(1..3)`). Normalised internally, so it need not be a
    /// unit vector. If it is not finite or has zero length the map cannot be
    /// built ([`CyclicError::ZeroAxis`]).
    pub axis_dir: [f64; 3],
    /// Node matching tolerance in model length units.
    ///
    /// In CalculiX this is the `*TIE, POSITION TOLERANCE` value (`tolloc`);
    /// when the deck gives none CalculiX uses
    /// `1e-10 * mean nearest-neighbour distance` of the independent side
    /// (`src/cyclicsymmetrymodels.f:616-643`). The port requires the caller
    /// to pass it explicitly. It is compared against a length (the distance
    /// between a rotated left node and its right counterpart), and it is also
    /// the radius below which a node counts as lying *on* the axis.
    pub tolerance: f64,
}

impl CyclicOptions {
    /// Options with the CalculiX default sector angle `360/sectors`.
    pub fn new(sectors: usize, axis_point: [f64; 3], axis_dir: [f64; 3], tolerance: f64) -> Self {
        Self {
            sectors,
            angle_deg: if sectors == 0 {
                0.0
            } else {
                360.0 / sectors as f64
            },
            axis_point,
            axis_dir,
            tolerance,
        }
    }

    /// The sector angle actually used, in degrees.
    ///
    /// Uses [`Self::angle_deg`] when that is a positive finite number
    /// (`N` not dividing 360°, `NGRAPH`/oversampling), otherwise the
    /// CalculiX default `360/sectors`.
    pub fn sector_angle_deg(&self) -> Result<f64, CyclicError> {
        if self.sectors == 0 {
            return Err(CyclicError::NoSectors);
        }
        if self.angle_deg.is_finite() && self.angle_deg > 0.0 {
            if self.angle_deg > 360.0 {
                return Err(CyclicError::InvalidAngle {
                    angle: self.angle_deg,
                });
            }
            Ok(self.angle_deg)
        } else {
            Ok(360.0 / self.sectors as f64)
        }
    }

    /// Unit vector along the axis (`xn,yn,zn` in CalculiX).
    pub fn unit_axis(&self) -> Result<[f64; 3], CyclicError> {
        let n = geometry::norm(self.axis_dir);
        if !n.is_finite() || n <= 0.0 {
            return Err(CyclicError::ZeroAxis);
        }
        Ok([
            self.axis_dir[0] / n,
            self.axis_dir[1] / n,
            self.axis_dir[2] / n,
        ])
    }

    /// Rotation matrix `R` that maps the left side onto the right side,
    /// i.e. `u_right = R * u_left` for the translational dofs.
    ///
    /// This is the classical Rodrigues matrix
    /// `R = cos(a) I + sin(a) [n]x + (1-cos(a)) n n^T` with `a` the sector
    /// angle and `n` the unit axis. CalculiX builds the same matrix in
    /// `src/cyclicsymmetrymodels.f:1145-1157` (for the `CONTACT` branch) with
    /// its Levi-Civita tensor `e(:,:,:)`.
    pub fn rotation(&self) -> Result<[[f64; 3]; 3], CyclicError> {
        let axis = self.unit_axis()?;
        let angle = self.sector_angle_deg()?;
        Ok(geometry::rotation_matrix(angle.to_radians(), axis))
    }
}

/// Node indices of the two sides of the datum sector, 0-based into the
/// coordinate array passed to [`crate::build_map`].
///
/// The naming follows the geometry (`doc/CalculiX.tex:12671`: "the right
/// boundary of the sector exhibits the same displacements as the left
/// boundary"): `left` is the side the sector is rotated *from*, `right` the
/// side it is rotated *to*. In a CalculiX deck the left side is the
/// **dependent** (`*TIE` slave) surface and the right side the **independent**
/// (master) surface, as in `test/greencyc1.inp` (`*TIE` line `left,right`).
/// Rotating the datum sector from left to right reproduces the next sector
/// (`doc/CalculiX.tex:21624`: "The rotational direction for the
/// multiplication of the datum sector is from the dependent surface (slave)
/// to the independent surface (master)").
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CyclicSides {
    pub left: Vec<usize>,
    pub right: Vec<usize>,
}

impl CyclicSides {
    pub fn new(left: Vec<usize>, right: Vec<usize>) -> Self {
        Self { left, right }
    }
}

/// Result of the node pairing ([`crate::build_map`]).
#[derive(Debug, Clone, PartialEq)]
pub struct CyclicMap {
    /// `(left, right)` node pairs, in the order of [`CyclicSides::left`].
    pub pairs: Vec<(usize, usize)>,
    /// Rotation matrix that maps the left side onto the right side, so that
    /// the coupling equation is `u_right = rotation * u_left`.
    pub rotation: [[f64; 3]; 3],
    /// Left-side nodes without counterpart (excluding nodes on the axis).
    /// Non-empty means the mesh does not match and the coupling is
    /// incomplete; [`crate::cyclic_equations`] refuses to build equations
    /// then.
    pub unmatched_left: Vec<usize>,
    /// Right-side nodes without counterpart (excluding nodes on the axis).
    pub unmatched_right: Vec<usize>,
}

impl CyclicMap {
    /// Number of node pairs.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// True when no node was paired at all.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// True when every (non-axis) node of both sides found a counterpart.
    pub fn is_complete(&self) -> bool {
        self.unmatched_left.is_empty() && self.unmatched_right.is_empty()
    }

    /// Right-side node coupled to `left`, if any.
    pub fn right_of(&self, left: usize) -> Option<usize> {
        self.pairs
            .iter()
            .find_map(|&(l, r)| (l == left).then_some(r))
    }

    /// Left-side node coupled to `right`, if any.
    pub fn left_of(&self, right: usize) -> Option<usize> {
        self.pairs
            .iter()
            .find_map(|&(l, r)| (r == right).then_some(l))
    }
}

/// Errors of the cyclic symmetry module.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CyclicError {
    #[error("cyclic symmetry needs at least one sector, got 0")]
    NoSectors,
    #[error("sector angle {angle}° is not in (0, 360]")]
    InvalidAngle { angle: f64 },
    #[error("the cyclic symmetry axis direction is zero or not finite")]
    ZeroAxis,
    #[error("node matching tolerance must be positive and finite, got {tolerance}")]
    InvalidTolerance { tolerance: f64 },
    #[error("both cyclic symmetry sides must contain at least one node")]
    EmptySides,
    #[error("node {node} is out of range ({nodes} coordinates given)")]
    NodeOutOfRange { node: usize, nodes: usize },
    #[error("node {node} occurs more than once on the {side} cyclic side")]
    DuplicateSideNode { node: usize, side: &'static str },
    #[error("node {node} belongs to both cyclic sides")]
    NodeOnBothSides { node: usize },
    #[error(
        "cyclic symmetry pairing incomplete: {left} left node(s) and {right} right node(s) \
         have no counterpart (first: left {first_left:?}, right {first_right:?}); nodes on the \
         axis are ignored and need no counterpart"
    )]
    UnmatchedNodes {
        left: usize,
        right: usize,
        first_left: Option<usize>,
        first_right: Option<usize>,
    },
    #[error(
        "cyclic coupling needs at least the 3 translational dofs per node, got {dofs_per_node}"
    )]
    UnsupportedDofs { dofs_per_node: usize },
    #[error("expected {nodes} values (one per node), got {values}")]
    LengthMismatch { nodes: usize, values: usize },
    #[error("{nodes} nodes cannot be expanded into {sectors} sectors (size overflow)")]
    TooManyNodes { nodes: usize, sectors: usize },
    #[error(
        "seam of sector {sector} is not coherent: right node {right} and left node {left} \
         coincide geometrically but differ by {distance:.3e} (coordinate or displacement)"
    )]
    SeamMismatch {
        left: usize,
        right: usize,
        sector: usize,
        distance: f64,
    },
}
