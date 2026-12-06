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

/// Positions of the dark fringes within `|x| ≤ x_max`, refined to sub-sample
/// accuracy with a parabola through each minimum and its two neighbours.
/// `x` must be uniformly spaced and increasing.
///
/// A dark fringe is a local minimum below a quarter of the peak that is also
/// the lowest such minimum within `±min_separation`. The second condition
/// rejects the small ripple (e.g. from the band-limit cut-off) that creates
/// extra local minima on dim, slowly varying parts of the pattern.
pub fn dark_fringes(x: &[f64], intensity: &[f64], x_max: f64, min_separation: f64) -> Vec<f64> {
    assert_eq!(x.len(), intensity.len());
    if x.len() < 3 {
        return Vec::new();
    }
    let inside = |i: usize| x[i].abs() <= x_max;
    let peak = (0..x.len())
        .filter(|&i| inside(i))
        .map(|i| intensity[i])
        .fold(0.0, f64::max);
    let candidates: Vec<usize> = (1..x.len() - 1)
        .filter(|&i| {
            let (l, c, r) = (intensity[i - 1], intensity[i], intensity[i + 1]);
            inside(i) && c < 0.25 * peak && c < l && c <= r
        })
        .collect();
    let lowest_nearby = |i: usize| {
        candidates.iter().all(|&j| {
            j == i
                || (x[j] - x[i]).abs() > min_separation
                || intensity[j] > intensity[i]
                || (intensity[j] == intensity[i] && j > i)
        })
    };
    let dx = x[1] - x[0];
    candidates
        .iter()
        .copied()
        .filter(|&i| lowest_nearby(i))
        .map(|i| {
            let (l, c, r) = (intensity[i - 1], intensity[i], intensity[i + 1]);
            x[i] + 0.5 * dx * (l - r) / (l - 2.0 * c + r)
        })
        .collect()
}

/// Mean distance between adjacent dark fringes of a double-slit profile, or
/// `None` if fewer than two are found. Searches
/// `|x| ≤ fringe_search_half_width` and merges minima closer than half the
/// expected period `λz/d`, so spacings within ±50 % of it are measurable.
pub fn fringe_spacing(
    x: &[f64],
    intensity: &[f64],
    slit: &DoubleSlit,
    wavelength: f64,
    z: f64,
) -> Option<f64> {
    let period = wavelength * z / slit.separation;
    let half_width = fringe_search_half_width(slit, wavelength, z);
    let dark = dark_fringes(x, intensity, half_width, 0.5 * period);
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
    fn dark_fringes_are_sub_sample_accurate_and_envelope_independent() {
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
        let dark = dark_fringes(&x, &intensity, 3.0 * period, 0.5 * period);
        assert_eq!(dark.len(), 6);
        // The envelope's slope biases each parabola fit by ≲ dx/50.
        for (m, x0) in dark.iter().enumerate() {
            let exact = 0.004 + (m as f64 - 2.5) * period;
            assert!((x0 - exact).abs() < 2e-4, "{dark:?}");
        }
        let spacing = (dark[5] - dark[0]) / 5.0;
        assert!((spacing - period).abs() < 2e-4 * period, "{spacing}");
    }

    /// Far-field profile with d/a = 2.2, so the envelope zero at λz/a lies
    /// inside ±3 periods, plus an optional ripple of 1e-3 of the peak.
    fn far_field_profile(ripple: f64) -> (DoubleSlit, f64, f64, Vec<f64>, Vec<f64>) {
        let slit = DoubleSlit {
            width: 50e-6,
            separation: 110e-6,
            height: f64::INFINITY,
        };
        // Period ≈ 1.8 mm, sampled every 2 µm out to ±8 mm.
        let (wavelength, z) = (500e-9, 0.4);
        let peak = crate::analytic::fraunhofer_intensity(&slit, 1.0, wavelength, 0.0, z);
        let x: Vec<f64> = (-4000..4000).map(|i| i as f64 * 2e-6).collect();
        let intensity = x
            .iter()
            .map(|&x| {
                crate::analytic::fraunhofer_intensity(&slit, 1.0, wavelength, x, z)
                    + ripple * peak * (1.0 + (2.0 * PI * x / 20e-6).cos())
            })
            .collect();
        (slit, wavelength, z, x, intensity)
    }

    #[test]
    fn envelope_zeros_are_not_counted_as_fringes() {
        let (slit, wavelength, z, x, intensity) = far_field_profile(0.0);
        let period = wavelength * z / slit.separation;
        // Over ±3 periods the envelope zeros at ±2.2 periods are minima too.
        let all = dark_fringes(&x, &intensity, 3.0 * period, 0.0);
        assert_eq!(all.len(), 8, "6 fringes and 2 envelope zeros");
        let half_width = fringe_search_half_width(&slit, wavelength, z);
        assert_eq!(
            dark_fringes(&x, &intensity, half_width, 0.5 * period).len(),
            4
        );
        let spacing = fringe_spacing(&x, &intensity, &slit, wavelength, z).unwrap();
        assert!(
            (spacing / period - 1.0).abs() < 1e-3,
            "{spacing} vs {period}"
        );
    }

    #[test]
    fn ripple_on_dim_regions_is_not_counted_as_fringes() {
        let (slit, wavelength, z, x, intensity) = far_field_profile(1e-3);
        let period = wavelength * z / slit.separation;
        let half_width = fringe_search_half_width(&slit, wavelength, z);
        assert!(dark_fringes(&x, &intensity, half_width, 0.0).len() > 100);
        let spacing = fringe_spacing(&x, &intensity, &slit, wavelength, z).unwrap();
        assert!(
            (spacing / period - 1.0).abs() < 1e-3,
            "{spacing} vs {period}"
        );
    }

    #[test]
    fn no_spacing_without_two_fringes() {
        let slit = DoubleSlit {
            width: 1.0,
            separation: 2.0,
            height: f64::INFINITY,
        };
        let x = [-1.0, 0.0, 1.0];
        assert_eq!(fringe_spacing(&x, &[1.0, 0.0, 1.0], &slit, 1.0, 1.0), None);
        assert_eq!(fringe_spacing(&[0.0], &[1.0], &slit, 1.0, 1.0), None);
        assert_eq!(fringe_spacing(&[], &[], &slit, 1.0, 1.0), None);
    }
}
