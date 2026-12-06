//! Error and fringe measures used to compare simulations with theory.

use crate::aperture::DoubleSlit;
use crate::complex::Complex;

/// Half-width of the region where comparisons are made: the aperture's
/// half-extent `(d + a)/2` plus two widths `λz/a` of the single-slit
/// envelope. It holds the light that matters while staying at modest angles.
pub fn central_half_width(slit: &DoubleSlit, wavelength: f64, z: f64) -> f64 {
    (slit.separation + slit.width) / 2.0 + 2.0 * wavelength * z / slit.width
}

/// Half-width of the region searched for dark fringes: three fringe periods
/// `p = λz/d`, but kept `p/4` inside the first zero of the single-slit
/// envelope at `λz/a`, which is not an interference fringe. As `d > a`, the
/// two fringes at `±p/2` are always included.
pub fn fringe_search_half_width(slit: &DoubleSlit, wavelength: f64, z: f64) -> f64 {
    let period = wavelength * z / slit.separation;
    (3.0 * period).min(wavelength * z / slit.width - 0.25 * period)
}

/// Relative L2 error `‖a − b‖₂ / ‖b‖₂` of real samples (`b` is the reference).
pub fn relative_l2(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let err: f64 = a.iter().zip(b).map(|(p, q)| (p - q) * (p - q)).sum();
    let norm: f64 = b.iter().map(|q| q * q).sum();
    (err / norm).sqrt()
}

/// Relative L2 error `‖a − b‖₂ / ‖b‖₂` of complex samples.
pub fn relative_l2_complex(a: &[Complex], b: &[Complex]) -> f64 {
    assert_eq!(a.len(), b.len());
    let err: f64 = a.iter().zip(b).map(|(p, q)| (*p - *q).norm_sqr()).sum();
    let norm: f64 = b.iter().map(|q| q.norm_sqr()).sum();
    (err / norm).sqrt()
}

/// Positions of the dark fringes (local intensity minima below a quarter of
/// the peak) within `|x| ≤ x_max`, refined to sub-sample accuracy with a
/// parabola through each minimum and its two neighbours. `x` must be
/// uniformly spaced and increasing.
///
/// Dark fringes are used rather than bright ones because, in the far field,
/// they are the zeros of `cos²(π d sin θ / λ)` and the single-slit envelope
/// does not move them, whereas it pulls bright fringes towards the axis.
pub fn dark_fringes(x: &[f64], intensity: &[f64], x_max: f64) -> Vec<f64> {
    assert_eq!(x.len(), intensity.len());
    let inside = |i: usize| x[i].abs() <= x_max;
    let peak = (0..x.len())
        .filter(|&i| inside(i))
        .map(|i| intensity[i])
        .fold(0.0, f64::max);
    let dx = x[1] - x[0];
    (1..x.len() - 1)
        .filter(|&i| {
            let (l, c, r) = (intensity[i - 1], intensity[i], intensity[i + 1]);
            inside(i) && c < 0.25 * peak && c < l && c <= r
        })
        .map(|i| {
            let (l, c, r) = (intensity[i - 1], intensity[i], intensity[i + 1]);
            x[i] + 0.5 * dx * (l - r) / (l - 2.0 * c + r)
        })
        .collect()
}

/// Mean distance between adjacent dark fringes within `|x| ≤ x_max`, or
/// `None` if fewer than two are found.
pub fn fringe_spacing(x: &[f64], intensity: &[f64], x_max: f64) -> Option<f64> {
    let dark = dark_fringes(x, intensity, x_max);
    match (dark.first(), dark.last()) {
        (Some(first), Some(last)) if dark.len() >= 2 => {
            Some((last - first) / (dark.len() - 1) as f64)
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn relative_errors() {
        assert_eq!(relative_l2(&[1.0, 2.0], &[1.0, 2.0]), 0.0);
        assert!((relative_l2(&[3.0, 4.0], &[0.0, 5.0]) - (10.0f64).sqrt() / 5.0).abs() < 1e-15);
        let b = [Complex::new(3.0, 4.0)];
        assert_eq!(relative_l2_complex(&[Complex::ZERO], &b), 1.0);
    }

    #[test]
    fn dark_fringe_spacing_is_sub_sample_accurate_and_envelope_independent() {
        // Period 0.37 (not a multiple of dx = 0.01) under a sinc² envelope
        // with d/a = 5, offset by 0.004.
        let period = 0.37;
        let x: Vec<f64> = (-500..500).map(|i| i as f64 * 0.01).collect();
        let intensity: Vec<f64> = x
            .iter()
            .map(|&x| {
                let u = PI * 0.2 * (x - 0.004) / period;
                let envelope = if u == 0.0 { 1.0 } else { (u.sin() / u).powi(2) };
                envelope * (PI * (x - 0.004) / period).cos().powi(2)
            })
            .collect();
        let dark = dark_fringes(&x, &intensity, 3.0 * period);
        assert_eq!(dark.len(), 6);
        // The envelope's slope biases each parabola fit by ≲ dx/50.
        for (m, x0) in dark.iter().enumerate() {
            let exact = 0.004 + (m as f64 - 2.5) * period;
            assert!((x0 - exact).abs() < 2e-4, "{dark:?}");
        }
        let spacing = fringe_spacing(&x, &intensity, 3.0 * period).unwrap();
        assert!((spacing - period).abs() < 2e-4 * period, "{spacing}");
    }

    #[test]
    fn envelope_zeros_are_not_counted_as_fringes() {
        // d/a = 2: the envelope zero at λz/a = 2p lies within ±3p.
        let slit = DoubleSlit {
            width: 50e-6,
            separation: 100e-6,
            height: f64::INFINITY,
        };
        // Period p = 2 mm, sampled every 2 µm out to ±8 mm.
        let (wavelength, z) = (500e-9, 0.4);
        let period = wavelength * z / slit.separation;
        let x: Vec<f64> = (-4000..4000).map(|i| i as f64 * 2e-6).collect();
        let intensity: Vec<f64> = x
            .iter()
            .map(|&x| crate::analytic::fraunhofer_intensity(&slit, 1.0, wavelength, x, z))
            .collect();
        assert_eq!(dark_fringes(&x, &intensity, 3.0 * period).len(), 8);
        let half_width = fringe_search_half_width(&slit, wavelength, z);
        assert_eq!(dark_fringes(&x, &intensity, half_width).len(), 4);
        let spacing = fringe_spacing(&x, &intensity, half_width).unwrap();
        assert!(
            (spacing / period - 1.0).abs() < 1e-3,
            "{spacing} vs {period}"
        );
    }

    #[test]
    fn no_spacing_without_two_fringes() {
        let x = [-1.0, 0.0, 1.0];
        assert_eq!(fringe_spacing(&x, &[1.0, 0.0, 1.0], 2.0), None);
    }
}
