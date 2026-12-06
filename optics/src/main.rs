//! Young's double-slit experiment simulated with the angular spectrum method.
//!
//! A zero-dependency proof of concept; see `optics/README.md`.

mod analytic;
mod aperture;
mod complex;
mod config;
mod fft;
mod field;
mod output;
mod propagation;

fn main() {
    println!("rinora optics: Young's double-slit PoC");
}
