//! Free-space propagation with the angular spectrum method (ASM).
//!
//! `U(x, y, z) = F⁻¹{ F{U(x, y, 0)} · H(fx, fy; z) }` with the exact transfer
//! function of the Helmholtz equation in vacuum,
//!
//! `H = exp(i·2π·z·√(1/λ² − fx² − fy²))`,
//!
//! which decays as `exp(−2π·z·√(fx² + fy² − 1/λ²))` for evanescent waves.
//! The continuous Fourier transform is approximated by the DFT, so the
//! window is periodic: light leaving one edge re-enters at the other.

use crate::complex::Complex;
use crate::fft::{fft2, ifft2};
use crate::field::Field;
use std::f64::consts::PI;

/// Propagate `field` a distance `z ≥ 0` (m) at wavelength `wavelength` (m).
///
/// With `band_limit`, spatial frequencies whose sampled `H` would oscillate
/// faster than its frequency spacing `1/L` can resolve are discarded (see
/// [`within_band_limit`]); otherwise they alias.
pub fn angular_spectrum(field: &Field, wavelength: f64, z: f64, band_limit: bool) -> Field {
    assert!(z >= 0.0, "back-propagation (z < 0) is not supported");
    let g = field.grid;
    let (lx, ly) = (g.width(), g.height());

    let mut data = field.data.clone();
    fft2(&mut data, g.nx, g.ny);
    for j in 0..g.ny {
        let fy = frequency(j, g.ny, ly);
        for i in 0..g.nx {
            let fx = frequency(i, g.nx, lx);
            let h = if band_limit && !within_band_limit(fx, fy, wavelength, z, lx, ly) {
                Complex::ZERO
            } else {
                transfer_function(fx, fy, wavelength, z)
            };
            data[j * g.nx + i] *= h;
        }
    }
    ifft2(&mut data, g.nx, g.ny);
    Field { grid: g, data }
}

/// Whether `(fx, fy)` satisfies the sampling condition of the transfer
/// function on an `lx × ly` window: the phase `φ` of `H` must change by at
/// most π between neighbouring frequency samples, `|∂φ/∂fx|/lx ≤ π` and
/// `|∂φ/∂fy|/ly ≤ π`. With `u = λfx`, `v = λfy`, `qx = 2z/lx`, `qy = 2z/ly`:
///
/// `u²(qx² + 1) + v² ≤ 1`  and  `u² + v²(qy² + 1) ≤ 1`.
///
/// Geometrically, each kept plane wave moves at most half a window sideways
/// along each axis over `z`. Both ellipses lie inside `u² + v² ≤ 1`, so every
/// evanescent wave is dropped. On an axis this is Matsushima & Shimobaba's
/// limit ([`band_limit_frequency`]); the 2-D form also holds at the corners
/// of the frequency plane, where a per-axis square would not.
pub fn within_band_limit(fx: f64, fy: f64, wavelength: f64, z: f64, lx: f64, ly: f64) -> bool {
    let (u2, v2) = ((wavelength * fx).powi(2), (wavelength * fy).powi(2));
    let (qx, qy) = (2.0 * z / lx, 2.0 * z / ly);
    u2 * (qx * qx + 1.0) + v2 <= 1.0 && u2 + v2 * (qy * qy + 1.0) <= 1.0
}

/// Exact free-space transfer function `H(fx, fy; z)`.
pub fn transfer_function(fx: f64, fy: f64, wavelength: f64, z: f64) -> Complex {
    let arg = 1.0 / (wavelength * wavelength) - fx * fx - fy * fy;
    if arg >= 0.0 {
        Complex::from_phase(2.0 * PI * z * arg.sqrt())
    } else {
        Complex::new((-2.0 * PI * z * (-arg).sqrt()).exp(), 0.0)
    }
}

/// On-axis band limit `1 / (λ·√((2·Δf·z)² + 1))` with frequency spacing
/// `Δf = 1/L` (Matsushima & Shimobaba, Opt. Express 17, 19662, 2009).
pub fn band_limit_frequency(wavelength: f64, z: f64, window: f64) -> f64 {
    let two_df_z = 2.0 * z / window;
    1.0 / (wavelength * (two_df_z * two_df_z + 1.0).sqrt())
}

/// Spatial frequency (1/m) of DFT bin `k` for `n` samples spanning `l` m,
/// in FFT order: `0, 1, …, ⌈n/2⌉−1, −⌊n/2⌋, …, −1` (divided by `l`).
pub fn frequency(k: usize, n: usize, l: f64) -> f64 {
    let signed = if k < n.div_ceil(2) {
        k as f64
    } else {
        k as f64 - n as f64
    };
    signed / l
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Grid;

    const WAVELENGTH: f64 = 500e-9;

    fn max_err(a: &Field, b: &Field) -> f64 {
        a.data
            .iter()
            .zip(&b.data)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max)
    }

    /// `exp(i·2π·(fx·x + fy·y))` sampled on the grid.
    fn tilted_plane_wave(g: Grid, fx: f64, fy: f64) -> Field {
        let mut f = Field::plane_wave(g, 0.0);
        for j in 0..g.ny {
            for i in 0..g.nx {
                f.data[j * g.nx + i] = Complex::from_phase(2.0 * PI * (fx * g.x(i) + fy * g.y(j)));
            }
        }
        f
    }

    #[test]
    fn frequencies_follow_fft_order() {
        let fs: Vec<f64> = (0..4).map(|k| frequency(k, 4, 2.0)).collect();
        assert_eq!(fs, [0.0, 0.5, -1.0, -0.5]);
        assert_eq!(frequency(0, 1, 1.0), 0.0);
    }

    #[test]
    fn zero_distance_is_identity() {
        let g = Grid {
            nx: 16,
            ny: 8,
            dx: 1e-6,
        };
        let f = tilted_plane_wave(g, 3.0 / g.width(), -2.0 / g.height());
        let out = angular_spectrum(&f, WAVELENGTH, 0.0, true);
        assert!(max_err(&f, &out) < 1e-14);
    }

    #[test]
    fn tilted_plane_wave_gains_exact_phase() {
        // A plane wave on a DFT frequency is an exact eigenfunction: the
        // result must be the input times exp(i·kz·z), to rounding error.
        let g = Grid {
            nx: 32,
            ny: 16,
            dx: 2e-6,
        };
        let (fx, fy) = (5.0 / g.width(), -3.0 / g.height());
        let z = 1e-3;
        let f = tilted_plane_wave(g, fx, fy);
        let out = angular_spectrum(&f, WAVELENGTH, z, false);
        let kz = 2.0 * PI * (1.0 / (WAVELENGTH * WAVELENGTH) - fx * fx - fy * fy).sqrt();
        let mut expected = f.clone();
        for u in expected.data.iter_mut() {
            *u *= Complex::from_phase(kz * z);
        }
        assert!(max_err(&out, &expected) < 1e-12);
    }

    #[test]
    fn evanescent_wave_decays() {
        // dx = λ/4 resolves frequencies up to 2/λ, beyond the cut-off 1/λ.
        let g = Grid {
            nx: 64,
            ny: 1,
            dx: WAVELENGTH / 4.0,
        };
        let fx = 24.0 / g.width(); // 1.5/λ
        let z = WAVELENGTH;
        let f = tilted_plane_wave(g, fx, 0.0);
        let out = angular_spectrum(&f, WAVELENGTH, z, false);
        let decay = (-2.0 * PI * z * (fx * fx - 1.0 / (WAVELENGTH * WAVELENGTH)).sqrt()).exp();
        for (u, v) in out.data.iter().zip(&f.data) {
            assert!((*u - v.scale(decay)).abs() < 1e-12);
        }
    }

    /// A pseudo-random field (xorshift64) for the energy and semigroup tests.
    fn noise_field(g: Grid) -> Field {
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut f = Field::plane_wave(g, 0.0);
        for u in f.data.iter_mut() {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            *u = Complex::from_phase((seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 * PI);
        }
        f
    }

    #[test]
    fn propagation_conserves_power_without_evanescent_waves() {
        // With dx = λ every DFT frequency satisfies fx² + fy² < 1/λ², so |H| = 1.
        let g = Grid {
            nx: 32,
            ny: 32,
            dx: WAVELENGTH,
        };
        let f = noise_field(g);
        let out = angular_spectrum(&f, WAVELENGTH, 1e-4, false);
        assert!((out.power() - f.power()).abs() < 1e-12 * f.power());
    }

    #[test]
    fn propagation_composes() {
        // Without band limit, H(z1)·H(z2) = H(z1 + z2) exactly.
        let g = Grid {
            nx: 32,
            ny: 16,
            dx: 1e-6,
        };
        let f = noise_field(g);
        let two_steps = angular_spectrum(
            &angular_spectrum(&f, WAVELENGTH, 2e-5, false),
            WAVELENGTH,
            3e-5,
            false,
        );
        let one_step = angular_spectrum(&f, WAVELENGTH, 5e-5, false);
        assert!(max_err(&two_steps, &one_step) < 1e-12);
    }

    #[test]
    fn band_limit_holds_off_axis_and_drops_evanescent_corners() {
        // L = 2.048 mm, z = 0.5 mm: f_lim ≈ 0.9/λ, below the Nyquist
        // frequency for dx = 0.25 µm.
        let (l, z) = (2.048e-3, 0.5e-3);
        let f_lim = band_limit_frequency(WAVELENGTH, z, l);
        assert!(within_band_limit(0.9999 * f_lim, 0.0, WAVELENGTH, z, l, l));
        assert!(!within_band_limit(1.0001 * f_lim, 0.0, WAVELENGTH, z, l, l));
        // Inside the per-axis square but evanescent: must be dropped.
        let corner = 0.95 * f_lim;
        assert!(2.0 * (WAVELENGTH * corner).powi(2) > 1.0);
        assert!(!within_band_limit(corner, corner, WAVELENGTH, z, l, l));
        // Every kept wave moves at most L/2 sideways along x and along y.
        for i in 0..=200 {
            for j in 0..=200 {
                let (fx, fy) = (i as f64 / 200.0 * f_lim, j as f64 / 200.0 * f_lim);
                if !within_band_limit(fx, fy, WAVELENGTH, z, l, l) {
                    continue;
                }
                let (u, v) = (WAVELENGTH * fx, WAVELENGTH * fy);
                let cos = (1.0 - u * u - v * v).sqrt();
                assert!(
                    z * u.max(v) / cos <= l / 2.0 * (1.0 + 1e-12),
                    "({fx}, {fy})"
                );
            }
        }
    }

    #[test]
    fn band_limit_removes_aliased_frequencies() {
        let g = Grid {
            nx: 64,
            ny: 1,
            dx: 2e-6,
        };
        let z = 1e-3;
        let f_lim = band_limit_frequency(WAVELENGTH, z, g.width());
        // Equivalent geometric statement: tan θ_max = L / (2z).
        let sin_max = WAVELENGTH * f_lim;
        let tan_max = sin_max / (1.0 - sin_max * sin_max).sqrt();
        assert!((tan_max - g.width() / (2.0 * z)).abs() < 1e-12);

        let low = tilted_plane_wave(g, 1.0 / g.width(), 0.0);
        let high = tilted_plane_wave(g, 20.0 / g.width(), 0.0);
        assert!(1.0 / g.width() < f_lim && 20.0 / g.width() > f_lim);
        let low_out = angular_spectrum(&low, WAVELENGTH, z, true);
        let high_out = angular_spectrum(&high, WAVELENGTH, z, true);
        assert!((low_out.power() - low.power()).abs() < 1e-12 * low.power());
        assert!(high_out.power() < 1e-24);
    }
}
