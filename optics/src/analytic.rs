//! Reference solutions for the double slit, used to validate the ASM.
//!
//! - **Rayleigh–Sommerfeld** (exact scalar theory, infinitely long slits):
//!   the diffraction integral evaluated by quadrature. The ASM solves the
//!   same boundary-value problem, so it must converge to this.
//! - **Fresnel** (paraxial) diffraction: closed form via the Fresnel
//!   integrals, valid from the near field to the far field as long as
//!   angles stay small.
//! - **Fraunhofer** (far-field) diffraction: the textbook
//!   `sinc² × cos²` pattern, valid when `z ≫ (d + a)²/λ`.

use crate::aperture::DoubleSlit;
use crate::complex::Complex;
use crate::field::{Field, Grid};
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

/// Fresnel (paraxial) field of the double slit on the samples of `grid` at
/// distance `z`, for an incident plane wave of amplitude `amplitude`. The
/// aperture is separable, so
///
/// `U(x, y) = A₀·e^{ikz}·[F(x; −d/2) + F(x; +d/2)]·F(y; 0, h)`,
///
/// and only `nx + ny` one-dimensional factors need evaluating.
pub fn fresnel_field(
    slit: &DoubleSlit,
    amplitude: f64,
    wavelength: f64,
    z: f64,
    grid: Grid,
) -> Field {
    let along_x: Vec<Complex> = (0..grid.nx)
        .map(|i| {
            slit.centers().iter().fold(Complex::ZERO, |sum, &c| {
                sum + fresnel_slit_factor(grid.x(i), c, slit.width, wavelength, z)
            })
        })
        .collect();
    let carrier = Complex::from_phase(2.0 * PI * z / wavelength).scale(amplitude);
    let mut data = Vec::with_capacity(grid.len());
    for j in 0..grid.ny {
        let along_y = fresnel_slit_factor(grid.y(j), 0.0, slit.height, wavelength, z);
        data.extend(along_x.iter().map(|&fx| carrier * fx * along_y));
    }
    Field { grid, data }
}

/// 5-point Gauss–Legendre nodes and weights on `[-1, 1]`.
const GAUSS_LEGENDRE_5: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// Exact scalar field of infinitely long slits at `(x, z)` from the first
/// Rayleigh–Sommerfeld integral in two dimensions,
///
/// `U(x, z) = (i·k·z/2) ∫ U₀(ξ) H₁⁽¹⁾(kR)/R dξ`,  `R = √((x − ξ)² + z²)`,
///
/// with `U₀ = A₀` in the slits. It is evaluated by composite 5-point
/// Gauss–Legendre quadrature, each panel spanning at most 0.5 rad of the
/// phase `kR`, and requires `kz ≫ 1` for the Hankel expansion below.
pub fn rayleigh_sommerfeld_field(
    slit: &DoubleSlit,
    amplitude: f64,
    wavelength: f64,
    x: f64,
    z: f64,
) -> Complex {
    assert!(slit.height.is_infinite(), "needs infinitely long slits");
    let k = 2.0 * PI / wavelength;
    assert!(
        k * z > 1e3,
        "kz = {} is too small for the asymptotic H₁",
        k * z
    );
    let mut sum = Complex::ZERO;
    for c in slit.centers() {
        let lo = c - slit.width / 2.0;
        // |dR/dξ| = |x − ξ|/R ≤ min(|x − ξ|/z, 1) bounds the phase slope.
        let slope = ((x - lo).abs().max((x - lo - slit.width).abs()) / z).min(1.0);
        let panels = ((k * slit.width * slope / 0.5).ceil() as usize).max(4);
        let h = slit.width / panels as f64;
        for p in 0..panels {
            let mid = lo + (p as f64 + 0.5) * h;
            for (t, w) in GAUSS_LEGENDRE_5 {
                let r = (x - mid - 0.5 * h * t).hypot(z);
                sum += hankel1_large_argument(k * r).scale(0.5 * h * w / r);
            }
        }
    }
    sum * Complex::new(0.0, 0.5 * k * z * amplitude)
}

/// `H₁⁽¹⁾(u)` for `u ≫ 1` (DLMF 10.17.5, four terms; error `O(u⁻⁴)`):
/// `√(2/(πu))·e^{i(u − 3π/4)}·Σ iᵏ aₖ/uᵏ` with
/// `aₖ = 1, 3/8, −15/128, 105/1024`.
fn hankel1_large_argument(u: f64) -> Complex {
    let series = Complex::new(
        1.0 + 15.0 / (128.0 * u * u),
        3.0 / (8.0 * u) - 105.0 / (1024.0 * u * u * u),
    );
    Complex::from_phase(u - 0.75 * PI) * series * (2.0 / (PI * u)).sqrt()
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

    /// Composite 5-point Gauss–Legendre quadrature of `f` over `[a, b]`.
    fn integrate(f: impl Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
        let h = (b - a) / panels as f64;
        (0..panels)
            .map(|p| {
                let mid = a + (p as f64 + 0.5) * h;
                GAUSS_LEGENDRE_5
                    .iter()
                    .map(|(t, w)| 0.5 * h * w * f(mid + 0.5 * h * t))
                    .sum::<f64>()
            })
            .sum()
    }

    /// Independent check: quadrature of `∫₀ˣ exp(iπt²/2) dt` with panels much
    /// shorter than one oscillation.
    fn fresnel_by_quadrature(x: f64) -> (f64, f64) {
        let panels = 2000 + (200.0 * x * x) as usize;
        let c = integrate(|t| (FRAC_PI_2 * t * t).cos(), 0.0, x, panels);
        let s = integrate(|t| (FRAC_PI_2 * t * t).sin(), 0.0, x, panels);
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
        // Samples every λz/(16a) out to the second envelope zero.
        let grid = Grid {
            nx: 64,
            ny: 1,
            dx: wavelength * z / (16.0 * slit.width),
        };
        let fresnel = fresnel_field(&slit, 1.0, wavelength, z, grid);
        for (i, u) in fresnel.data.iter().enumerate() {
            let fraunhofer = fraunhofer_intensity(&slit, 1.0, wavelength, grid.x(i), z);
            assert!((u.norm_sqr() - fraunhofer).abs() < 1e-3 * peak, "i = {i}");
        }
    }

    #[test]
    fn rayleigh_sommerfeld_agrees_with_fresnel_at_small_angles() {
        // |x − ξ| ≤ 1.5 mm at z = 0.5 m keeps angles ≤ 3 mrad, so the
        // paraxial phase error k·z·θ⁴/8 is below 1e-4 rad.
        let slit = DoubleSlit {
            width: 400e-6,
            separation: 1e-3,
            height: f64::INFINITY,
        };
        let (wavelength, z) = (500e-9, 0.5);
        let grid = Grid {
            nx: 64,
            ny: 1,
            dx: 25e-6,
        };
        let fresnel = fresnel_field(&slit, 1.0, wavelength, z, grid);
        for (i, f) in fresnel.data.iter().enumerate() {
            let rs = rayleigh_sommerfeld_field(&slit, 1.0, wavelength, grid.x(i), z);
            assert!((rs - *f).abs() < 1e-5, "x = {}: {rs:?} vs {f:?}", grid.x(i));
        }
    }

    #[test]
    fn hankel_expansion_matches_bessel_integrals() {
        // Independent check with the integral representations (DLMF 10.9.6-7)
        // J₁(u) = (1/π)∫₀^π cos(τ − u sin τ) dτ and
        // Y₁(u) = (1/π)∫₀^π sin(u sin τ − τ) dτ − (1/π)∫₀^∞ 2 sinh t·e^{−u sinh t} dt.
        for u in [1e3, 7.5e3] {
            let j1 = integrate(|t| (t - u * t.sin()).cos(), 0.0, PI, 20_000) / PI;
            let y1 = (integrate(|t| (u * t.sin() - t).sin(), 0.0, PI, 20_000)
                - integrate(
                    |t| 2.0 * t.sinh() * (-u * t.sinh()).exp(),
                    0.0,
                    50.0 / u,
                    2_000,
                ))
                / PI;
            let h = hankel1_large_argument(u);
            assert!((h.re - j1).abs() < 1e-13, "J₁({u}): {} vs {j1}", h.re);
            assert!((h.im - y1).abs() < 1e-13, "Y₁({u}): {} vs {y1}", h.im);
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
