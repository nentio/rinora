//! Radix-2 Cooley–Tukey FFT (iterative, in place) and its 2-D extension.
//!
//! Conventions (no scaling on the forward transform):
//!
//! - forward: `X_k = Σ_n x_n e^{-2πi kn/N}`
//! - inverse: `x_n = (1/N) Σ_k X_k e^{+2πi kn/N}`
//!
//! Lengths must be powers of two. Twiddle factors are computed directly with
//! `sin_cos` rather than by repeated multiplication, so rounding errors do
//! not accumulate across a stage.

use crate::complex::Complex;
use std::f64::consts::PI;

pub fn fft(data: &mut [Complex]) {
    transform(data, -1.0);
}

pub fn ifft(data: &mut [Complex]) {
    transform(data, 1.0);
    let scale = 1.0 / data.len() as f64;
    for z in data.iter_mut() {
        *z = z.scale(scale);
    }
}

/// 2-D transform of a row-major `nx × ny` array (`data[iy * nx + ix]`):
/// a 1-D transform of every row, then of every column.
pub fn fft2(data: &mut [Complex], nx: usize, ny: usize) {
    transform2(data, nx, ny, fft);
}

pub fn ifft2(data: &mut [Complex], nx: usize, ny: usize) {
    transform2(data, nx, ny, ifft);
}

fn transform2(data: &mut [Complex], nx: usize, ny: usize, f: fn(&mut [Complex])) {
    assert_eq!(data.len(), nx * ny, "array size does not match nx × ny");
    for row in data.chunks_exact_mut(nx) {
        f(row);
    }
    let mut column = vec![Complex::ZERO; ny];
    for ix in 0..nx {
        for (iy, c) in column.iter_mut().enumerate() {
            *c = data[iy * nx + ix];
        }
        f(&mut column);
        for (iy, c) in column.iter().enumerate() {
            data[iy * nx + ix] = *c;
        }
    }
}

/// Unscaled DFT with kernel `e^{sign·2πi kn/N}`.
fn transform(data: &mut [Complex], sign: f64) {
    let n = data.len();
    assert!(n.is_power_of_two(), "FFT length {n} is not a power of two");

    // Reorder into bit-reversed index order.
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            data.swap(i, j);
        }
    }

    // Butterflies: merge pairs of length-`half` DFTs into length-`len` DFTs.
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        for k in 0..half {
            let w = Complex::from_phase(sign * 2.0 * PI * k as f64 / len as f64);
            for start in (0..n).step_by(len) {
                let u = data[start + k];
                let v = data[start + k + half] * w;
                data[start + k] = u + v;
                data[start + k + half] = u - v;
            }
        }
        len *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random samples in [-1, 1) (xorshift64).
    fn noise(n: usize, mut seed: u64) -> Vec<Complex> {
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        (0..n).map(|_| Complex::new(next(), next())).collect()
    }

    fn naive_dft(x: &[Complex]) -> Vec<Complex> {
        let n = x.len();
        (0..n)
            .map(|k| {
                let mut sum = Complex::ZERO;
                for (m, xm) in x.iter().enumerate() {
                    // Reduce k·m mod n first so the phase stays accurate.
                    let phase = -2.0 * PI * ((k * m) % n) as f64 / n as f64;
                    sum += *xm * Complex::from_phase(phase);
                }
                sum
            })
            .collect()
    }

    fn max_err(a: &[Complex], b: &[Complex]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max)
    }

    #[test]
    fn matches_naive_dft() {
        for (i, n) in [1, 2, 4, 8, 16, 128, 1024].into_iter().enumerate() {
            let x = noise(n, 0x9e37_79b9 + i as u64);
            let mut y = x.clone();
            fft(&mut y);
            let tol = 1e-13 * n as f64;
            assert!(max_err(&y, &naive_dft(&x)) < tol, "n = {n}");
        }
    }

    #[test]
    fn inverse_round_trip_and_parseval() {
        let n = 4096;
        let x = noise(n, 42);
        let mut y = x.clone();
        fft(&mut y);
        let energy_x: f64 = x.iter().map(|z| z.norm_sqr()).sum();
        let energy_y: f64 = y.iter().map(|z| z.norm_sqr()).sum::<f64>() / n as f64;
        assert!((energy_x - energy_y).abs() < 1e-12 * energy_x);
        ifft(&mut y);
        assert!(max_err(&x, &y) < 1e-13);
    }

    #[test]
    fn impulse_and_single_frequency() {
        let n = 16;
        let mut delta = vec![Complex::ZERO; n];
        delta[0] = Complex::ONE;
        fft(&mut delta);
        assert!(delta.iter().all(|z| (*z - Complex::ONE).abs() < 1e-15));

        // e^{+2πi·3n/N} has all its energy in bin 3.
        let mut tone: Vec<Complex> = (0..n)
            .map(|m| Complex::from_phase(2.0 * PI * 3.0 * m as f64 / n as f64))
            .collect();
        fft(&mut tone);
        for (k, z) in tone.iter().enumerate() {
            let expected = if k == 3 { n as f64 } else { 0.0 };
            assert!((*z - Complex::new(expected, 0.0)).abs() < 1e-13, "bin {k}");
        }
    }

    #[test]
    fn fft2_matches_separable_naive_dft() {
        let (nx, ny) = (8, 4);
        let x = noise(nx * ny, 7);
        let mut y = x.clone();
        fft2(&mut y, nx, ny);

        // Naive 2-D DFT, written out in full.
        for ky in 0..ny {
            for kx in 0..nx {
                let mut sum = Complex::ZERO;
                for iy in 0..ny {
                    for ix in 0..nx {
                        let phase = -2.0
                            * PI
                            * (((kx * ix) % nx) as f64 / nx as f64
                                + ((ky * iy) % ny) as f64 / ny as f64);
                        sum += x[iy * nx + ix] * Complex::from_phase(phase);
                    }
                }
                assert!((y[ky * nx + kx] - sum).abs() < 1e-12);
            }
        }

        ifft2(&mut y, nx, ny);
        assert!(max_err(&x, &y) < 1e-14);
    }

    #[test]
    fn fft2_with_single_row_is_1d_fft() {
        let x = noise(64, 3);
        let (mut a, mut b) = (x.clone(), x);
        fft2(&mut a, 64, 1);
        fft(&mut b);
        assert_eq!(a, b);
    }
}
