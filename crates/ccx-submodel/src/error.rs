//! Errors produced by the submodel boundary interpolation.

use std::path::PathBuf;

/// Everything that can go wrong while reading an FRD field or interpolating
/// it onto a mesh.
#[derive(Debug, thiserror::Error)]
pub enum SubmodelError {
    #[error("cannot read FRD file '{path}': {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("malformed FRD file at line {line}: {message}")]
    FrdFormat { line: usize, message: String },

    #[error("FRD file ends inside an open block (line {line})")]
    Truncated { line: usize },

    #[error("FRD file contains no DISP/NDTEMP data for step {step}")]
    StepNotFound { step: usize },

    #[error("model has no nodes")]
    EmptyModel,

    #[error("model has no element of a supported continuum type")]
    NoSupportedElements,

    #[error("element {element} has {given} nodes but type requires {expected}")]
    NodeCount {
        element: i32,
        expected: usize,
        given: usize,
    },

    #[error("element {element} refers to node index {index}, but the model has only {nodes} nodes")]
    BadConnectivity {
        element: i32,
        index: usize,
        nodes: usize,
    },

    #[error("element {element} is degenerate (zero size or singular Jacobian)")]
    DegenerateElement { element: i32 },

    #[error("step {step} has no displacement block")]
    NoDisplacements { step: usize },

    #[error("step {step} has no temperature block")]
    NoTemperatures { step: usize },

    #[error("element {element}: node {node} has no displacement value in the FRD field")]
    MissingDisplacement { element: i32, node: i32 },

    #[error("element {element}: node {node} has no temperature value in the FRD field")]
    MissingTemperature { element: i32, node: i32 },

    #[error("node {node} at ({x}, {y}, {z}) lies outside the interpolation mesh")]
    NodeOutsideMesh { node: i32, x: f64, y: f64, z: f64 },
}
