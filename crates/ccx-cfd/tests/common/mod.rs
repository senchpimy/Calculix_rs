//! Shared structured meshes for the CFD integration tests.
#![allow(dead_code)]

use ccx_cfd::CfdMesh;
use ccx_model::ElementType;

/// A structured quadrilateral grid on `[0, lx] x [0, ly]` with unit thickness.
///
/// Node `(i, j)` is `j * (nx + 1) + i`; elements are counter-clockwise
/// `CPS4` quads.
pub struct Grid {
    pub mesh: CfdMesh,
    pub nx: usize,
    pub ny: usize,
    pub lx: f64,
    pub ly: f64,
}

impl Grid {
    pub fn new(lx: f64, ly: f64, nx: usize, ny: usize) -> Self {
        let mut coords = Vec::with_capacity((nx + 1) * (ny + 1));
        for j in 0..=ny {
            for i in 0..=nx {
                coords.push([lx * i as f64 / nx as f64, ly * j as f64 / ny as f64, 0.0]);
            }
        }
        let mut connectivity = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            for i in 0..nx {
                let a = j * (nx + 1) + i;
                connectivity.push(vec![a, a + 1, a + nx + 2, a + nx + 1]);
            }
        }
        let ne = nx * ny;
        let mesh = CfdMesh {
            etypes: vec![ElementType::CPS4; ne],
            connectivity,
            coords,
            thickness: vec![1.0; ne],
        };
        Self {
            mesh,
            nx,
            ny,
            lx,
            ly,
        }
    }

    pub fn node(&self, i: usize, j: usize) -> usize {
        j * (self.nx + 1) + i
    }

    pub fn x(&self, i: usize) -> f64 {
        self.lx * i as f64 / self.nx as f64
    }

    pub fn y(&self, j: usize) -> f64 {
        self.ly * j as f64 / self.ny as f64
    }

    /// Bottom edge, both corners included.
    pub fn bottom(&self) -> Vec<usize> {
        (0..=self.nx).map(|i| self.node(i, 0)).collect()
    }

    /// Top edge, both corners included.
    pub fn top(&self) -> Vec<usize> {
        (0..=self.nx).map(|i| self.node(i, self.ny)).collect()
    }

    /// Left edge without the corners.
    pub fn left(&self) -> Vec<usize> {
        (1..self.ny).map(|j| self.node(0, j)).collect()
    }

    /// Right edge without the corners.
    pub fn right(&self) -> Vec<usize> {
        (1..self.ny).map(|j| self.node(self.nx, j)).collect()
    }

    /// Vertical line of nodes at the middle of the domain.
    pub fn mid_column(&self) -> Vec<usize> {
        (0..=self.ny).map(|j| self.node(self.nx / 2, j)).collect()
    }

    /// Integrate the x velocity across the mid column (unit thickness).
    pub fn mid_flow_rate(&self, u: &[[f64; 3]]) -> f64 {
        let i = self.nx / 2;
        let dy = self.ly / self.ny as f64;
        (0..self.ny)
            .map(|j| {
                let a = u[self.node(i, j)][0];
                let b = u[self.node(i, j + 1)][0];
                0.5 * (a + b) * dy
            })
            .sum()
    }
}

/// A single `C3D8` unit cube, used for the element-level Stokes comparison.
pub fn unit_cube() -> CfdMesh {
    let coords = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    CfdMesh {
        etypes: vec![ElementType::C3D8],
        connectivity: vec![(0..8).collect()],
        coords,
        thickness: Vec::new(),
    }
}
