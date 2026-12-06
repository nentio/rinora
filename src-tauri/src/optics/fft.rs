//! Radix-2 Cooley–Tukey fast Fourier transform.
//!
//! Conventions (same as NumPy):
//! forward  `X[k] = Σₙ x[n]·e^{-2πi·kn/N}`,
//! inverse  `x[n] = (1/N)·Σₖ X[k]·e^{+2πi·kn/N}`.
//! Lengths must be powers of two.

use super::complex::Complex;
use std::f64::consts::PI;

/// In-place forward DFT.
pub fn fft(data: &mut [Complex]) {
    transform(data, -1.0);
}

/// In-place inverse DFT, including the `1/N` normalisation.
pub fn ifft(data: &mut [Complex]) {
    transform(data, 1.0);
    let scale = 1.0 / data.len() as f64;
    for z in data.iter_mut() {
        *z = *z * scale;
    }
}

/// In-place forward 2-D DFT of a row-major `ny × nx` array.
pub fn fft2(data: &mut [Complex], nx: usize, ny: usize) {
    transform2(data, nx, ny, fft);
}

/// In-place inverse 2-D DFT of a row-major `ny × nx` array.
pub fn ifft2(data: &mut [Complex], nx: usize, ny: usize) {
    transform2(data, nx, ny, ifft);
}

/// Sample frequencies of an `n`-point DFT with sample spacing `d`, in DFT order:
/// `0, 1, …, ⌈n/2⌉ − 1, −⌊n/2⌋, …, −1` divided by `n·d` (`[0]` for `n = 1`).
pub fn frequencies(n: usize, d: f64) -> Vec<f64> {
    let span = n as f64 * d;
    (0..n)
        .map(|k| {
            let k = if k < n.div_ceil(2) {
                k as f64
            } else {
                k as f64 - n as f64
            };
            k / span
        })
        .collect()
}

fn transform(data: &mut [Complex], sign: f64) {
    let n = data.len();
    assert!(
        n.is_power_of_two(),
        "FFT length must be a power of two, got {n}"
    );
    if n == 1 {
        return;
    }

    // Reorder the input into bit-reversed index order.
    let bits = n.trailing_zeros();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if j > i {
            data.swap(i, j);
        }
    }

    // Butterflies. Each twiddle factor is computed directly rather than by
    // repeated multiplication, so rounding errors do not accumulate.
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        for k in 0..half {
            let w = Complex::cis(sign * 2.0 * PI * k as f64 / len as f64);
            for start in (0..n).step_by(len) {
                let a = data[start + k];
                let b = data[start + k + half] * w;
                data[start + k] = a + b;
                data[start + k + half] = a - b;
            }
        }
        len *= 2;
    }
}

fn transform2(data: &mut [Complex], nx: usize, ny: usize, f: fn(&mut [Complex])) {
    assert_eq!(data.len(), nx * ny, "array size does not match nx × ny");
    for row in data.chunks_exact_mut(nx) {
        f(row);
    }
    if ny > 1 {
        let mut column = vec![Complex::ZERO; ny];
        for ix in 0..nx {
            for (iy, z) in column.iter_mut().enumerate() {
                *z = data[iy * nx + ix];
            }
            f(&mut column);
            for (iy, z) in column.iter().enumerate() {
                data[iy * nx + ix] = *z;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Direct O(N²) evaluation of the forward DFT.
    fn naive_dft(x: &[Complex]) -> Vec<Complex> {
        let n = x.len();
        (0..n)
            .map(|k| {
                x.iter().enumerate().fold(Complex::ZERO, |acc, (j, &v)| {
                    let phase = -2.0 * PI * ((k * j) % n) as f64 / n as f64;
                    acc + v * Complex::cis(phase)
                })
            })
            .collect()
    }

    /// Deterministic pseudo-random test signal.
    fn signal(n: usize) -> Vec<Complex> {
        let mut state = 12345_u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        (0..n).map(|_| Complex::new(next(), next())).collect()
    }

    fn max_error(a: &[Complex], b: &[Complex]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(x, y)| (*x - *y).abs())
            .fold(0.0, f64::max)
    }

    #[test]
    fn matches_naive_dft() {
        for n in [1, 2, 4, 8, 64, 256] {
            let x = signal(n);
            let mut y = x.clone();
            fft(&mut y);
            assert!(max_error(&y, &naive_dft(&x)) < 1e-12 * n as f64, "n = {n}");
        }
    }

    #[test]
    fn inverse_round_trip_and_parseval() {
        let n = 4096;
        let x = signal(n);
        let mut y = x.clone();
        fft(&mut y);
        let energy_x: f64 = x.iter().map(|z| z.norm_sqr()).sum();
        let energy_y: f64 = y.iter().map(|z| z.norm_sqr()).sum::<f64>() / n as f64;
        assert!((energy_x - energy_y).abs() < 1e-12 * energy_x);
        ifft(&mut y);
        assert!(max_error(&x, &y) < 1e-14);
    }

    #[test]
    fn two_dimensional_matches_naive_separable_dft() {
        let (nx, ny) = (8, 4);
        let x = signal(nx * ny);
        let mut y = x.clone();
        fft2(&mut y, nx, ny);

        let mut expected = Vec::new();
        for row in x.chunks(nx) {
            expected.extend(naive_dft(row));
        }
        for ix in 0..nx {
            let column: Vec<_> = (0..ny).map(|iy| expected[iy * nx + ix]).collect();
            for (iy, z) in naive_dft(&column).into_iter().enumerate() {
                expected[iy * nx + ix] = z;
            }
        }
        assert!(max_error(&y, &expected) < 1e-12);

        ifft2(&mut y, nx, ny);
        assert!(max_error(&x, &y) < 1e-14);
    }

    #[test]
    fn single_frequency_lands_in_its_bin() {
        let n = 32;
        let f = frequencies(n, 0.5);
        assert_eq!(f[1], 1.0 / 16.0);
        assert_eq!(f[n / 2], -1.0);
        assert_eq!(f[n - 1], -1.0 / 16.0);
        assert_eq!(frequencies(1, 1e-6), [0.0]);

        let k = 5;
        let mut x: Vec<_> = (0..n)
            .map(|j| Complex::cis(2.0 * PI * (k * j) as f64 / n as f64))
            .collect();
        fft(&mut x);
        for (i, z) in x.iter().enumerate() {
            let expected = if i == k { n as f64 } else { 0.0 };
            assert!((z.abs() - expected).abs() < 1e-12);
        }
    }

    #[test]
    #[should_panic(expected = "power of two")]
    fn rejects_non_power_of_two() {
        fft(&mut [Complex::ZERO; 6]);
    }
}
