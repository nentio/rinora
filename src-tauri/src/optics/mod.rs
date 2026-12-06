//! Scalar wave-optics simulation of Young's double-slit experiment.
//!
//! The engine uses only the Rust standard library and knows nothing about the
//! user interface. All quantities are `f64` in SI units (metres, W/m², …).

pub mod analytic;
pub mod aperture;
pub mod complex;
pub mod fft;
pub mod field;
pub mod params;
pub mod propagation;
pub mod simulation;
pub mod validation;
