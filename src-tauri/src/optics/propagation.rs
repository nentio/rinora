//! Free-space propagation by the angular spectrum method (ASM).
//!
//! A field in the plane `z = 0` is decomposed into plane waves,
//! `A(fx, fy) = F{U(x, y, 0)}`, each of which advances by the exact
//! Helmholtz transfer function
//!
//! `H(fx, fy; z) = exp(i·2πz·√(1/λ² − fx² − fy²))`,
//!
//! so `U(x, y, z) = F⁻¹{A·H}`. Components with `fx² + fy² > 1/λ²` are evanescent
//! and decay as `exp(−2πz·√(fx² + fy² − 1/λ²))`. The discrete transforms make the
//! window periodic: light leaving one side re-enters on the other.

use super::complex::Complex;
use super::fft;
use super::field::{Field, Grid};
use std::f64::consts::PI;

/// Propagates `field` a distance `distance ≥ 0` (m) along `+z`.
///
/// With `band_limit`, plane-wave components that would travel further sideways
/// than half the window along either axis are removed before they can wrap
/// around: a component is kept only if it propagates and
/// `z·|fx|/w ≤ Lx/2` and `z·|fy|/w ≤ Ly/2`, with `w = √(1/λ² − fx² − fy²)`.
/// These are also the conditions for the phase of `H` to be sampled at the
/// Nyquist rate on the frequency grid. On one axis they reduce to
/// [`band_limit_frequency`].
pub fn propagate(field: &Field, distance: f64, band_limit: bool) -> Field {
    let grid = field.grid;
    let mut values = field.values.clone();
    fft::fft2(&mut values, grid.nx, grid.ny);
    let h = transfer_function(&grid, field.wavelength, distance, band_limit);
    for (u, h) in values.iter_mut().zip(&h) {
        *u = *u * *h;
    }
    fft::ifft2(&mut values, grid.nx, grid.ny);
    Field {
        grid,
        wavelength: field.wavelength,
        values,
    }
}

/// Transfer function `H(fx, fy; z)` on the DFT frequency grid, row-major.
pub fn transfer_function(
    grid: &Grid,
    wavelength: f64,
    distance: f64,
    band_limit: bool,
) -> Vec<Complex> {
    assert!(distance >= 0.0, "propagation distance must be non-negative");
    let fx = fft::frequencies(grid.nx, grid.dx);
    // A 1-D field is uniform along y; dy is unused there and may be anything.
    let fy = if grid.is_1d() {
        vec![0.0]
    } else {
        fft::frequencies(grid.ny, grid.dy)
    };
    let inv_lambda = 1.0 / wavelength;
    let carrier = Complex::cis(2.0 * PI * inv_lambda * distance);
    let (half_x, half_y) = (grid.width() / 2.0, grid.height() / 2.0);

    let mut h = Vec::with_capacity(grid.len());
    for &fy in &fy {
        for &fx in &fx {
            let f2 = fx * fx + fy * fy;
            let remainder = inv_lambda * inv_lambda - f2;
            if band_limit {
                // Sideways travel z·f/w on each axis must stay within half the window.
                let w = remainder.max(0.0).sqrt();
                let inside = remainder > 0.0
                    && distance * fx.abs() <= half_x * w
                    && (grid.is_1d() || distance * fy.abs() <= half_y * w);
                if !inside {
                    h.push(Complex::ZERO);
                    continue;
                }
            }
            h.push(if remainder >= 0.0 {
                // e^{ikz} · e^{i2πz(√(1/λ² − f²) − 1/λ)}. The bracket is rewritten as
                // −f²/(√(1/λ² − f²) + 1/λ) to avoid cancellation for small f.
                carrier * Complex::cis(-2.0 * PI * distance * f2 / (remainder.sqrt() + inv_lambda))
            } else {
                Complex::new((-2.0 * PI * distance * (-remainder).sqrt()).exp(), 0.0)
            });
        }
    }
    h
}

/// Highest spatial frequency `f` (1/m) along one axis, with the other frequency
/// zero, whose transfer-function phase is still sampled at the Nyquist rate on a
/// window of width `window`:
///
/// `f_limit = 1 / (λ·√((2z/L)² + 1))`, i.e. `z·tan θ = L/2`
///
/// (Matsushima & Shimobaba, Opt. Express 17, 19662 (2009), with `L` the full,
/// already zero-padded window).
pub fn band_limit_frequency(wavelength: f64, distance: f64, window: f64) -> f64 {
    let ratio = 2.0 * distance / window;
    1.0 / (wavelength * (ratio * ratio + 1.0).sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wrap(phase: f64) -> f64 {
        Complex::cis(phase).arg()
    }

    fn phase_error(a: f64, b: f64) -> f64 {
        wrap(a - b).abs()
    }

    #[test]
    fn plane_wave_gains_phase_kz() {
        let grid = Grid {
            nx: 64,
            ny: 32,
            dx: 2e-6,
            dy: 3e-6,
        };
        let wavelength = 632.8e-9;
        let z = 0.123;
        let field = Field::plane_wave(grid, wavelength, 1.5);
        let out = propagate(&field, z, true);
        let kz = 2.0 * PI * z / wavelength;
        for u in &out.values {
            assert!((u.abs() - 1.5).abs() < 1e-12);
            assert!(phase_error(u.arg(), kz) < 1e-9);
        }
    }

    #[test]
    fn tilted_plane_wave_follows_exact_dispersion_relation() {
        // A strongly tilted wave (sin θ ≈ 0.39) checks the non-paraxial phase.
        let grid = Grid {
            nx: 256,
            ny: 1,
            dx: 0.4e-6,
            dy: 1.0,
        };
        let wavelength = 500e-9;
        let fx = 50.0 / grid.width();
        let z = 1e-3;
        let field = Field {
            grid,
            wavelength,
            values: (0..grid.nx)
                .map(|j| Complex::cis(2.0 * PI * fx * grid.x(j)))
                .collect(),
        };
        let out = propagate(&field, z, false);
        let kz = 2.0 * PI * z * (1.0 / (wavelength * wavelength) - fx * fx).sqrt();
        for (j, u) in out.values.iter().enumerate() {
            assert!((u.abs() - 1.0).abs() < 1e-12);
            assert!(phase_error(u.arg(), 2.0 * PI * fx * grid.x(j) + kz) < 1e-11);
        }
    }

    #[test]
    fn evanescent_wave_decays() {
        // dx < λ/2, so the grid resolves frequencies above 1/λ.
        let grid = Grid {
            nx: 64,
            ny: 1,
            dx: 0.1e-6,
            dy: 1.0,
        };
        let wavelength = 500e-9;
        let fx = 20.0 / grid.width(); // 3.125/µm > 1/λ = 2/µm
        let z = 0.2e-6;
        let field = Field {
            grid,
            wavelength,
            values: (0..grid.nx)
                .map(|j| Complex::cis(2.0 * PI * fx * grid.x(j)))
                .collect(),
        };
        let out = propagate(&field, z, false);
        let decay = (-2.0 * PI * z * (fx * fx - 1.0 / (wavelength * wavelength)).sqrt()).exp();
        for u in &out.values {
            assert!((u.abs() - decay).abs() < 1e-12);
        }
    }

    #[test]
    fn unitary_without_band_limit_and_composes() {
        let grid = Grid {
            nx: 128,
            ny: 64,
            dx: 5e-6,
            dy: 5e-6,
        };
        let mut field = Field::plane_wave(grid, 633e-9, 1.0);
        for (n, u) in field.values.iter_mut().enumerate() {
            *u = Complex::new((n as f64 * 0.37).sin(), (n as f64 * 0.11).cos());
        }
        let p0 = field.power();
        let once = propagate(&field, 0.03, false);
        assert!((once.power() - p0).abs() < 1e-12 * p0);

        let twice = propagate(&propagate(&field, 0.01, false), 0.02, false);
        let max_diff = once
            .values
            .iter()
            .zip(&twice.values)
            .map(|(a, b)| (*a - *b).abs())
            .fold(0.0, f64::max);
        // Phases reach kz ≈ 3·10⁵ rad, so a few ulps are ~10⁻¹⁰ rad.
        assert!(max_diff < 1e-9);
    }

    #[test]
    fn band_limit_removes_components_that_would_wrap_around() {
        let (wavelength, z, window) = (500e-9, 0.1, 1e-3);
        let f_limit = band_limit_frequency(wavelength, z, window);
        // At the limit a ray travels exactly half the window sideways.
        let sin = wavelength * f_limit;
        let tan = sin / (1.0 - sin * sin).sqrt();
        assert!((z * tan - window / 2.0).abs() < 1e-12);

        let grid = Grid {
            nx: 256,
            ny: 1,
            dx: window / 256.0,
            dy: 1.0,
        };
        let h = transfer_function(&grid, wavelength, z, true);
        let fx = fft::frequencies(grid.nx, grid.dx);
        for (h, fx) in h.iter().zip(fx) {
            assert_eq!(h.abs() == 0.0, fx.abs() > f_limit, "fx = {fx}");
        }
    }

    #[test]
    fn two_dimensional_band_limit_couples_the_axes() {
        // 633 nm light, window 0.1 mm square, z = 0.0667 mm. The component
        // fx = fy ≈ 0.95/µm lies within each axis's one-dimensional limit but would
        // travel ~75 µm > 50 µm sideways along each axis.
        let (wavelength, z, window) = (633e-9, 0.0667e-3, 0.1e-3);
        let n = 256;
        let grid = Grid {
            nx: n,
            ny: n,
            dx: window / n as f64,
            dy: window / n as f64,
        };
        let h = transfer_function(&grid, wavelength, z, true);
        let f = fft::frequencies(n, grid.dx);
        let limit = band_limit_frequency(wavelength, z, window);
        let mut removed_inside_axis_limits = false;
        for (iy, &fy) in f.iter().enumerate() {
            for (ix, &fx) in f.iter().enumerate() {
                let w2 = 1.0 / (wavelength * wavelength) - fx * fx - fy * fy;
                let kept = h[iy * n + ix].abs() > 0.0;
                if kept {
                    let w = w2.sqrt();
                    assert!(z * fx.abs() / w <= window / 2.0 * (1.0 + 1e-12));
                    assert!(z * fy.abs() / w <= window / 2.0 * (1.0 + 1e-12));
                } else if fx.abs() <= limit && fy.abs() <= limit {
                    removed_inside_axis_limits = true;
                }
            }
        }
        assert!(removed_inside_axis_limits);
    }
}
