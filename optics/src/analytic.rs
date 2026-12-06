//! Analytical predictions for the double slit, used to validate the ASM.
//!
//! - **Fresnel** (paraxial) diffraction: closed form via the Fresnel
//!   integrals, valid from the near field to the far field as long as
//!   angles stay small.
//! - **Fraunhofer** (far-field) diffraction: the textbook
//!   `sinc² × cos²` pattern, valid when `z ≫ (d + a)²/λ`.

use crate::aperture::DoubleSlit;
use crate::complex::Complex;
use std::f64::consts::{FRAC_PI_2, PI};

/// Fresnel integrals `C(x) = ∫₀ˣ cos(πt²/2) dt` and `S(x) = ∫₀ˣ sin(πt²/2) dt`.
///
/// Power series for `|x| < 1.5`, otherwise the continued fraction for the
/// complementary error function evaluated with the modified Lentz method
/// (Numerical Recipes, 3rd ed., §6.8). Accurate to ~1e-15.
pub fn fresnel_integrals(x: f64) -> (f64, f64) {
    const EPS: f64 = 1e-16;
    const TINY: f64 = 1e-300;
    const MAX_ITER: usize = 200;

    let ax = x.abs();
    let (c, s) = if ax < 1e-150 {
        (ax, 0.0)
    } else if ax < 1.5 {
        // C = Σ (-1)^n (π/2)^{2n} x^{4n+1} / ((2n)! (4n+1)),
        // S = Σ (-1)^n (π/2)^{2n+1} x^{4n+3} / ((2n+1)! (4n+3)).
        // `term` is (π x²/2)^k x / k!; even k feed C, odd k feed S.
        let fact = FRAC_PI_2 * ax * ax;
        let (mut c, mut s) = (ax, 0.0);
        let mut term = ax;
        for k in 1..MAX_ITER {
            term *= fact / k as f64;
            let sign = if (k / 2) % 2 == 0 { 1.0 } else { -1.0 };
            let contribution = sign * term / (2 * k + 1) as f64;
            if k % 2 == 0 {
                c += contribution;
            } else {
                s += contribution;
            }
            if term < EPS * c.abs().max(s.abs()) {
                break;
            }
        }
        (c, s)
    } else {
        let pix2 = PI * ax * ax;
        let mut b = Complex::new(1.0, -pix2);
        let mut cc = Complex::new(1.0 / TINY, 0.0);
        let mut d = Complex::ONE / b;
        let mut h = d;
        let mut n = -1.0;
        for _ in 1..MAX_ITER {
            n += 2.0;
            let a = Complex::new(-n * (n + 1.0), 0.0);
            b = b + Complex::new(4.0, 0.0);
            d = Complex::ONE / (a * d + b);
            cc = b + a / cc;
            let del = cc * d;
            h *= del;
            if (del.re - 1.0).abs() + del.im.abs() < EPS {
                break;
            }
        }
        h *= Complex::new(ax, -ax);
        let cs = Complex::new(0.5, 0.5) * (Complex::ONE - Complex::from_phase(0.5 * pix2) * h);
        (cs.re, cs.im)
    };
    if x < 0.0 { (-c, -s) } else { (c, s) }
}

/// 1-D Fresnel diffraction factor of a single slit `[center ± width/2]`:
///
/// `F(x) = (1/√(iλz)) ∫ exp(iπ(x − ξ)²/(λz)) dξ = ((1 − i)/2)·[E(t₂) − E(t₁)]`,
///
/// with `E = C + iS` and `t = √(2/(λz))·(edge − x)`. An infinitely wide slit
/// gives `F = 1` (the incident wave is unchanged).
pub fn fresnel_slit_factor(x: f64, center: f64, width: f64, wavelength: f64, z: f64) -> Complex {
    if width.is_infinite() {
        return Complex::ONE;
    }
    let scale = (2.0 / (wavelength * z)).sqrt();
    let (c1, s1) = fresnel_integrals(scale * (center - width / 2.0 - x));
    let (c2, s2) = fresnel_integrals(scale * (center + width / 2.0 - x));
    Complex::new(0.5, -0.5) * Complex::new(c2 - c1, s2 - s1)
}

/// Fresnel (paraxial) field of the double slit at `(x, y, z)` for an incident
/// plane wave of amplitude `amplitude`. The aperture is separable, so
///
/// `U = A₀·e^{ikz}·[F(x; −d/2) + F(x; +d/2)]·F(y; 0, h)`.
pub fn fresnel_field(
    slit: &DoubleSlit,
    amplitude: f64,
    wavelength: f64,
    x: f64,
    y: f64,
    z: f64,
) -> Complex {
    let along_x: Complex = slit.centers().iter().fold(Complex::ZERO, |sum, &c| {
        sum + fresnel_slit_factor(x, c, slit.width, wavelength, z)
    });
    let along_y = fresnel_slit_factor(y, 0.0, slit.height, wavelength, z);
    Complex::from_phase(2.0 * PI * z / wavelength) * along_x * along_y * amplitude
}

/// Fraunhofer (far-field) irradiance of infinitely long slits at `(x, z)`.
///
/// From the asymptotic Rayleigh–Sommerfeld solution in 2-D, with
/// `r = √(x² + z²)`, `sin θ = x/r`, `cos θ = z/r` and `f = sin θ / λ`:
///
/// `I = A₀² · cos²θ / (λ r) · [2a · sinc(a f) · cos(π d f)]²`,
/// `sinc(u) = sin(πu)/(πu)`.
///
/// For small angles this is the textbook
/// `I ≈ (4a²A₀²/(λz)) · sinc²(ax/(λz)) · cos²(πdx/(λz))`, whose fringes are
/// spaced `λz/d` under an envelope with first zeros at `x = ±λz/a`.
pub fn fraunhofer_intensity(
    slit: &DoubleSlit,
    amplitude: f64,
    wavelength: f64,
    x: f64,
    z: f64,
) -> f64 {
    let r = x.hypot(z);
    let (sin_t, cos_t) = (x / r, z / r);
    let f = sin_t / wavelength;
    let spectrum = 2.0 * slit.width * sinc(slit.width * f) * (PI * slit.separation * f).cos();
    amplitude * amplitude * cos_t * cos_t / (wavelength * r) * spectrum * spectrum
}

fn sinc(u: f64) -> f64 {
    if u == 0.0 {
        1.0
    } else {
        (PI * u).sin() / (PI * u)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Independent check: composite Gauss–Legendre quadrature of
    /// `∫₀ˣ exp(iπt²/2) dt` with panels much shorter than one oscillation.
    fn fresnel_by_quadrature(x: f64) -> (f64, f64) {
        let nodes = [
            (-0.906_179_845_938_664, 0.236_926_885_056_189),
            (-0.538_469_310_105_683, 0.478_628_670_499_366),
            (0.0, 0.568_888_888_888_889),
            (0.538_469_310_105_683, 0.478_628_670_499_366),
            (0.906_179_845_938_664, 0.236_926_885_056_189),
        ];
        let panels = 2000 + (200.0 * x * x) as usize;
        let h = x / panels as f64;
        let (mut c, mut s) = (0.0, 0.0);
        for p in 0..panels {
            let mid = (p as f64 + 0.5) * h;
            for (t, w) in nodes {
                let u = mid + 0.5 * h * t;
                let phase = FRAC_PI_2 * u * u;
                c += 0.5 * h * w * phase.cos();
                s += 0.5 * h * w * phase.sin();
            }
        }
        (c, s)
    }

    #[test]
    fn fresnel_integrals_match_tabulated_values() {
        // Abramowitz & Stegun, Table 7.7.
        let table = [
            (0.5, 0.492_344_225_9, 0.064_732_432_9),
            (1.0, 0.779_893_400_4, 0.438_259_147_4),
            (2.0, 0.488_253_406_1, 0.343_415_678_4),
        ];
        for (x, c_ref, s_ref) in table {
            let (c, s) = fresnel_integrals(x);
            assert!((c - c_ref).abs() < 1e-9, "C({x}) = {c}");
            assert!((s - s_ref).abs() < 1e-9, "S({x}) = {s}");
        }
    }

    #[test]
    fn fresnel_integrals_match_quadrature_on_both_branches() {
        for x in [0.01, 0.3, 1.0, 1.49, 1.51, 2.5, 4.0, 7.3, 15.0, 30.0] {
            let (c, s) = fresnel_integrals(x);
            let (cq, sq) = fresnel_by_quadrature(x);
            assert!((c - cq).abs() < 1e-12, "C({x}): {c} vs {cq}");
            assert!((s - sq).abs() < 1e-12, "S({x}): {s} vs {sq}");
        }
    }

    #[test]
    fn fresnel_integrals_are_odd_and_tend_to_one_half() {
        let (c, s) = fresnel_integrals(-1.0);
        let (cp, sp) = fresnel_integrals(1.0);
        assert_eq!((c, s), (-cp, -sp));
        let (c, s) = fresnel_integrals(1e6);
        assert!((c - 0.5).abs() < 1e-6 && (s - 0.5).abs() < 1e-6);
        assert_eq!(fresnel_integrals(0.0), (0.0, 0.0));
    }

    #[test]
    fn very_wide_slit_leaves_the_wave_unchanged() {
        let f = fresnel_slit_factor(0.0, 0.0, 1.0, 500e-9, 0.1);
        assert!((f - Complex::ONE).abs() < 2e-3);
        assert_eq!(
            fresnel_slit_factor(0.0, 0.0, f64::INFINITY, 500e-9, 0.1),
            Complex::ONE
        );
    }

    #[test]
    fn fresnel_tends_to_fraunhofer_in_the_far_field() {
        let slit = DoubleSlit {
            width: 20e-6,
            separation: 100e-6,
            height: f64::INFINITY,
        };
        let wavelength = 500e-9;
        // z = 2000·(d + a)²/λ: deep in the far field, angles ≤ 0.02 rad.
        let z = 2000.0 * (120e-6f64).powi(2) / wavelength;
        let peak = fraunhofer_intensity(&slit, 1.0, wavelength, 0.0, z);
        for k in -40..=40 {
            let x = k as f64 * 0.05 * wavelength * z / slit.width;
            let fresnel = fresnel_field(&slit, 1.0, wavelength, x, 0.0, z).norm_sqr();
            let fraunhofer = fraunhofer_intensity(&slit, 1.0, wavelength, x, z);
            assert!((fresnel - fraunhofer).abs() < 1e-3 * peak, "x = {x}");
        }
    }

    #[test]
    fn fraunhofer_fringe_spacing_and_envelope_zero() {
        let slit = DoubleSlit {
            width: 20e-6,
            separation: 100e-6,
            height: f64::INFINITY,
        };
        let (wavelength, z) = (500e-9, 1.0);
        let peak = fraunhofer_intensity(&slit, 1.0, wavelength, 0.0, z);
        assert!((peak - 4.0 * slit.width.powi(2) / (wavelength * z)).abs() < 1e-12 * peak);
        // Dark fringe half-way between bright ones (small-angle positions).
        let dark = fraunhofer_intensity(
            &slit,
            1.0,
            wavelength,
            0.5 * wavelength * z / slit.separation,
            z,
        );
        assert!(dark < 1e-6 * peak);
        // Envelope zero at sin θ = λ/a.
        let sin_t: f64 = wavelength / slit.width;
        let x0 = z * sin_t / (1.0 - sin_t * sin_t).sqrt();
        assert!(fraunhofer_intensity(&slit, 1.0, wavelength, x0, z) < 1e-20 * peak);
    }
}
