//! Reference solutions for the double slit, independent of the FFT propagator.
//!
//! * [`fraunhofer_intensity`]: far-field, paraxial closed form.
//! * [`fresnel_field`]: paraxial Fresnel diffraction integral, valid at any distance
//!   where the paraxial approximation holds.
//! * [`rayleigh_sommerfeld_field`]: first Rayleigh–Sommerfeld integral for infinitely
//!   long slits (the 1-D model). It solves the Helmholtz equation exactly for the
//!   same aperture field as the angular spectrum method, so any difference between
//!   the two is numerical error.
//!
//! The integrals run over the open slits only. Their integrands are smooth and
//! oscillatory, and are evaluated by composite 16-point Gauss–Legendre quadrature
//! with at most one radian of phase change per panel, which is accurate to near
//! machine precision. An integral that would need more than [`MAX_PANELS`] panels
//! (the kernel oscillates too fast, e.g. for `z` tiny compared with the screen) is
//! not evaluated, and the reference returns `None`.

use super::complex::Complex;
use super::params::Params;
use std::f64::consts::PI;
use std::sync::OnceLock;

/// Most quadrature panels per integral; bounds the cost of one reference value.
pub const MAX_PANELS: usize = 1024;

/// Smallest `kz` for the exact 1-D reference: the Hankel expansion needs `kr ≥ 100`.
pub const MIN_KZ: f64 = 100.0;

/// Fraunhofer irradiance (W/m²) at `(x, y)` on the screen:
///
/// `I = A₀²·(2a)²/(λz)·sinc²(ax/λz)·cos²(πdx/λz)`, times `h²/(λz)·sinc²(hy/λz)` in 2-D,
/// with `sinc u = sin(πu)/(πu)`.
pub fn fraunhofer_intensity(p: &Params, x: f64, y: f64) -> f64 {
    let lz = p.wavelength * p.distance;
    let a = p.slit_width;
    let fringes = (PI * p.slit_separation * x / lz).cos();
    let mut intensity =
        p.amplitude.powi(2) * 4.0 * a * a / lz * (sinc(a * x / lz) * fringes).powi(2);
    if p.ny > 1 {
        let h = p.slit_height;
        intensity *= h * h / lz * sinc(h * y / lz).powi(2);
    }
    intensity
}

/// Fresnel field (√(W/m²)) at `(x, y)` on the screen:
///
/// `U = A₀·e^{ikz}/(iλz) ∬_slits exp(iπ((x − x′)² + (y − y′)²)/(λz)) dx′dy′`,
///
/// which factorises into one 1-D integral per axis for rectangular slits. In 1-D the
/// `y` integral spans the whole line and contributes exactly `√(iλz)`.
///
/// `None` if the quadrature would need more than [`MAX_PANELS`] panels.
pub fn fresnel_field(p: &Params, x: f64, y: f64) -> Option<Complex> {
    let lz = p.wavelength * p.distance;
    let [left, right] = slit_intervals(p);
    let factor_x =
        fresnel_factor(lz, x, left.0, left.1)? + fresnel_factor(lz, x, right.0, right.1)?;
    let factor_y = if p.ny > 1 {
        fresnel_factor(lz, y, -p.slit_height / 2.0, p.slit_height / 2.0)?
    } else {
        Complex::ONE
    };
    let kz = 2.0 * PI * p.distance / p.wavelength;
    Some(Complex::cis(kz) * factor_x * factor_y * p.amplitude)
}

/// Rayleigh–Sommerfeld field (√(W/m²)) at `x` on the screen for infinitely long slits:
///
/// `U = A₀·(ikz/2) ∫_slits H₁⁽¹⁾(kr)/r dx′`, with `r = √((x − x′)² + z²)`.
///
/// `None` unless `kz ≥` [`MIN_KZ`], where the large-argument expansion of `H₁⁽¹⁾` is
/// accurate, or if the quadrature would need more than [`MAX_PANELS`] panels.
pub fn rayleigh_sommerfeld_field(p: &Params, x: f64) -> Option<Complex> {
    let k = 2.0 * PI / p.wavelength;
    let z = p.distance;
    if k * z < MIN_KZ || (k * z).is_nan() {
        return None;
    }
    let slit = |(lo, hi): (f64, f64)| {
        // |d(kr)/dx′| = k|x − x′|/r, largest at the far edge.
        let reach = (x - lo).abs().max((x - hi).abs());
        let slope = k * reach / reach.hypot(z);
        integrate(lo, hi, slope * (hi - lo), |xp| {
            let r = (x - xp).hypot(z);
            hankel1(1.0, k * r) * (1.0 / r)
        })
    };
    let [left, right] = slit_intervals(p);
    let integral = slit(left)? + slit(right)?;
    Some(Complex::new(0.0, k * z / 2.0) * integral * p.amplitude)
}

/// The two open intervals `[lo, hi]` of the slits along `x`.
fn slit_intervals(p: &Params) -> [(f64, f64); 2] {
    let (c, half) = (p.slit_separation / 2.0, p.slit_width / 2.0);
    [(-c - half, -c + half), (c - half, c + half)]
}

/// 1-D Fresnel factor of the opening `[lo, hi]` at screen coordinate `s`:
/// `(1/√(iλz)) ∫_lo^hi exp(iπ(s − x′)²/(λz)) dx′`. It tends to `1` as the opening
/// covers the whole line.
fn fresnel_factor(lz: f64, s: f64, lo: f64, hi: f64) -> Option<Complex> {
    let scale = PI / lz;
    let slope = 2.0 * scale * (s - lo).abs().max((s - hi).abs());
    let integral = integrate(lo, hi, slope * (hi - lo), |xp| {
        Complex::cis(scale * (s - xp).powi(2))
    })?;
    Some(Complex::cis(-PI / 4.0) * integral * (1.0 / lz.sqrt()))
}

/// `sin(πu)/(πu)`.
fn sinc(u: f64) -> f64 {
    if u == 0.0 {
        1.0
    } else {
        (PI * u).sin() / (PI * u)
    }
}

/// Hankel function of the first kind `H_ν⁽¹⁾(x)` from its large-argument expansion
/// (Abramowitz & Stegun 9.2.7), accurate to machine precision for `x ≥ 100`, `ν ≤ 1`:
///
/// `H_ν⁽¹⁾(x) ≈ √(2/(πx))·e^{i(x − νπ/2 − π/4)}·Σₖ iᵏ·aₖ(ν)/xᵏ`,
/// `aₖ(ν) = Πⱼ₌₁ᵏ (4ν² − (2j − 1)²) / (k!·8ᵏ)`.
fn hankel1(order: f64, x: f64) -> Complex {
    assert!(x >= MIN_KZ, "asymptotic Hankel expansion needs x ≥ 100");
    let mu = 4.0 * order * order;
    let mut term = Complex::ONE;
    let mut sum = Complex::ONE;
    for k in 1..=20 {
        let odd = (2 * k - 1) as f64;
        term = term * Complex::I * ((mu - odd * odd) / (k as f64 * 8.0 * x));
        sum += term;
        if term.abs() < 1e-18 {
            break;
        }
    }
    Complex::from_polar((2.0 / (PI * x)).sqrt(), x - order * PI / 2.0 - PI / 4.0) * sum
}

/// `∫_lo^hi f(x) dx` by composite 16-point Gauss–Legendre quadrature, with one panel
/// per radian of the integrand's total phase change `phase_change`. `None` if that
/// needs more than [`MAX_PANELS`] panels (or `phase_change` is not finite).
fn integrate(lo: f64, hi: f64, phase_change: f64, f: impl Fn(f64) -> Complex) -> Option<Complex> {
    if !phase_change.is_finite() || phase_change > MAX_PANELS as f64 {
        return None;
    }
    let panels = (phase_change.ceil() as usize).max(1);
    let width = (hi - lo) / panels as f64;
    let mut sum = Complex::ZERO;
    for n in 0..panels {
        let mid = lo + (n as f64 + 0.5) * width;
        for &(t, w) in gauss_legendre_16() {
            sum += f(mid + 0.5 * width * t) * w;
        }
    }
    Some(sum * (0.5 * width))
}

/// Nodes and weights of 16-point Gauss–Legendre quadrature on `[−1, 1]`, from Newton
/// iteration on the Legendre polynomial `P₁₆`.
fn gauss_legendre_16() -> &'static [(f64, f64)] {
    const N: usize = 16;
    static RULE: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    RULE.get_or_init(|| {
        (0..N)
            .map(|i| {
                let mut x = (PI * (i as f64 + 0.75) / (N as f64 + 0.5)).cos();
                let mut derivative = 0.0;
                for _ in 0..100 {
                    let (mut p0, mut p1) = (1.0, x);
                    for k in 2..=N {
                        let k = k as f64;
                        (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                    }
                    derivative = N as f64 * (x * p1 - p0) / (x * x - 1.0);
                    let step = p1 / derivative;
                    x -= step;
                    if step.abs() < 1e-16 {
                        break;
                    }
                }
                (x, 2.0 / ((1.0 - x * x) * derivative * derivative))
            })
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(distance: f64) -> Params {
        Params {
            wavelength: 500e-9,
            slit_width: 40e-6,
            slit_separation: 200e-6,
            distance,
            ..Params::default()
        }
    }

    #[test]
    fn gauss_legendre_integrates_polynomials_exactly() {
        let rule = gauss_legendre_16();
        assert!((rule.iter().map(|&(_, w)| w).sum::<f64>() - 2.0).abs() < 1e-14);
        // ∫₋₁¹ x³⁰ dx = 2/31 (degree 2N − 2).
        let integral: f64 = rule.iter().map(|&(x, w)| w * x.powi(30)).sum();
        assert!((integral - 2.0 / 31.0).abs() < 1e-14);
    }

    #[test]
    fn hankel_matches_bessel_integral_and_wronskian() {
        for x in [100.0, 1234.5, 1e6] {
            let h0 = hankel1(0.0, x);
            let h1 = hankel1(1.0, x);
            // J₁(x) = (1/2π)∫cos(τ − x sin τ)dτ over a period; the trapezoidal rule
            // converges exponentially for this periodic integrand once n ≫ x.
            if x < 1e4 {
                let n = 16384;
                let j1 = (0..n)
                    .map(|m| {
                        let tau = 2.0 * PI * m as f64 / n as f64;
                        (tau - x * tau.sin()).cos()
                    })
                    .sum::<f64>()
                    / n as f64;
                assert!((h1.re - j1).abs() < 1e-14, "x = {x}");
            }
            // J₁Y₀ − J₀Y₁ = Im(conj(H₁)·H₀) = 2/(πx).
            let wronskian = (h1.conj() * h0).im;
            assert!((wronskian * PI * x / 2.0 - 1.0).abs() < 1e-13, "x = {x}");
        }
    }

    #[test]
    fn fresnel_factor_reproduces_fresnel_integrals() {
        // For [0, √(λz/2)] at s = 0 the factor is (C(1) + iS(1))/(1 + i).
        // C(1) + iS(1) = Σₙ (iπ/2)ⁿ/(n!(2n + 1)), which converges quickly.
        let mut series = Complex::ZERO;
        let mut power = Complex::ONE;
        for n in 0..40 {
            series += power * (1.0 / (2 * n + 1) as f64);
            power = power * Complex::new(0.0, PI / 2.0) * (1.0 / (n + 1) as f64);
        }
        assert!((series.re - 0.779_893_400_4).abs() < 1e-10);
        assert!((series.im - 0.438_259_147_4).abs() < 1e-10);

        let lz = 0.3e-6;
        let factor = fresnel_factor(lz, 0.0, 0.0, (lz / 2.0).sqrt()).unwrap();
        let expected = series * Complex::new(0.5, -0.5);
        assert!((factor - expected).abs() < 1e-15);
    }

    #[test]
    fn fraunhofer_peak_and_zeros() {
        let p = params(1.0);
        let lz = p.wavelength * p.distance;
        let peak = 4.0 * p.slit_width.powi(2) / lz;
        assert!((fraunhofer_intensity(&p, 0.0, 0.0) - peak).abs() < 1e-12 * peak);
        // Interference minima at x = (m + ½)λz/d, envelope minima at x = mλz/a.
        for x in [0.5 * lz / p.slit_separation, lz / p.slit_width] {
            assert!(fraunhofer_intensity(&p, x, 0.0) < 1e-20 * peak);
        }
    }

    #[test]
    fn fresnel_tends_to_fraunhofer_in_the_far_field() {
        // At z = 400·(d + a)²/λ the dropped phase πx′²/(λz) is below 2·10⁻³ rad.
        let p = params(400.0 * params(1.0).fraunhofer_distance());
        let lz = p.wavelength * p.distance;
        let peak = fraunhofer_intensity(&p, 0.0, 0.0);
        for m in 0..40 {
            let x = m as f64 * 0.1 * lz / p.slit_width;
            let fresnel = fresnel_field(&p, x, 0.0).unwrap().norm_sqr();
            assert!((fresnel - fraunhofer_intensity(&p, x, 0.0)).abs() < 1e-5 * peak);
        }
    }

    #[test]
    fn rayleigh_sommerfeld_tends_to_fresnel_near_the_axis() {
        // Paraxial phase error ~ k·ρ⁴/(8z³), ρ = |x − x′| ≤ 0.5 mm: below 10⁻⁴ rad here.
        let p = params(0.2);
        for m in 0..20 {
            let x = m as f64 * 20e-6;
            let rs = rayleigh_sommerfeld_field(&p, x).unwrap();
            let fresnel = fresnel_field(&p, x, 0.0).unwrap();
            assert!(
                (rs - fresnel).abs() < 1e-4 * fresnel.abs().max(0.1),
                "x = {x}"
            );
        }
    }

    #[test]
    fn refuses_integrals_that_oscillate_too_fast() {
        // A screen 0.1 µm behind the slits, or an absurd wavelength: the Fresnel kernel
        // would need ~10⁶ (or ~10³⁰⁰) panels.
        for p in [
            Params {
                distance: 1e-7,
                ..params(1.0)
            },
            Params {
                wavelength: 1e-300,
                ..params(1.0)
            },
        ] {
            assert_eq!(fresnel_field(&p, 1e-2, 0.0), None);
        }
        assert_eq!(
            rayleigh_sommerfeld_field(
                &Params {
                    wavelength: 1e-300,
                    ..params(1.0)
                },
                1e-2
            ),
            None
        );
        // kz < 100: the Hankel expansion is not accurate.
        assert_eq!(rayleigh_sommerfeld_field(&params(1e-6), 0.0), None);
    }
}
