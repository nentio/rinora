//! Error measures for comparing a simulated screen with a reference solution.

use super::complex::Complex;
use super::simulation::Simulation;

/// Relative errors of a simulated screen against a reference.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Errors {
    /// `‖U − U_ref‖ / ‖U_ref‖` on the complex field (amplitude and phase).
    pub field: f64,
    /// `‖I − I_ref‖ / ‖I_ref‖` on the irradiance.
    pub intensity: f64,
}

/// Compares the screen field with `reference(x, y)` at the samples inside the
/// diffraction pattern ([`super::params::Params::pattern_half_width`]), using every
/// `stride`-th sample along each axis to bound the cost of slow references.
pub fn compare_field(
    sim: &Simulation,
    stride: usize,
    reference: impl Fn(f64, f64) -> Complex,
) -> Errors {
    let (values, expected): (Vec<Complex>, Vec<Complex>) = pattern_samples(sim, stride)
        .map(|(x, y, u)| (u, reference(x, y)))
        .unzip();
    let intensity = |v: &[Complex]| v.iter().map(|u| u.norm_sqr()).collect::<Vec<_>>();
    Errors {
        field: relative_error(&values, &expected),
        intensity: relative_error_real(&intensity(&values), &intensity(&expected)),
    }
}

/// Like [`compare_field`], for a reference known only as an irradiance.
pub fn compare_intensity(
    sim: &Simulation,
    stride: usize,
    reference: impl Fn(f64, f64) -> f64,
) -> f64 {
    let (values, expected): (Vec<f64>, Vec<f64>) = pattern_samples(sim, stride)
        .map(|(x, y, u)| (u.norm_sqr(), reference(x, y)))
        .unzip();
    relative_error_real(&values, &expected)
}

/// Relative L² error `‖u − v‖ / ‖v‖`.
pub fn relative_error(values: &[Complex], reference: &[Complex]) -> f64 {
    let diff: f64 = values
        .iter()
        .zip(reference)
        .map(|(u, v)| (*u - *v).norm_sqr())
        .sum();
    let norm: f64 = reference.iter().map(|v| v.norm_sqr()).sum();
    (diff / norm).sqrt()
}

/// Relative L² error `‖u − v‖ / ‖v‖` of real samples.
pub fn relative_error_real(values: &[f64], reference: &[f64]) -> f64 {
    let diff: f64 = values
        .iter()
        .zip(reference)
        .map(|(u, v)| (u - v).powi(2))
        .sum();
    let norm: f64 = reference.iter().map(|v| v * v).sum();
    (diff / norm).sqrt()
}

/// `(x, y, U)` of every `stride`-th screen sample inside the diffraction pattern.
fn pattern_samples(
    sim: &Simulation,
    stride: usize,
) -> impl Iterator<Item = (f64, f64, Complex)> + '_ {
    let grid = sim.screen.grid;
    let (half_x, half_y) = sim.params.pattern_half_width();
    let stride = stride.max(1);
    (0..grid.ny)
        .filter(move |&i| grid.y(i).abs() <= half_y && (grid.is_1d() || i % stride == 0))
        .flat_map(move |i| {
            (0..grid.nx)
                .filter(move |&j| grid.x(j).abs() <= half_x && j % stride == 0)
                .map(move |j| (grid.x(j), grid.y(i), sim.screen.values[i * grid.nx + j]))
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optics::params::Params;
    use crate::optics::simulation::run;

    #[test]
    fn relative_errors() {
        let a = [Complex::new(3.0, 0.0), Complex::new(0.0, 4.0)];
        let b = [Complex::new(3.0, 0.0), Complex::new(0.0, 5.0)];
        assert!((relative_error(&a, &b) - 1.0 / 34f64.sqrt()).abs() < 1e-15);
        assert!((relative_error_real(&[1.0, 2.0], &[1.0, 1.0]) - 0.5f64.sqrt()).abs() < 1e-15);
    }

    #[test]
    fn compares_only_inside_the_pattern() {
        let p = Params {
            nx: 4096,
            dx: 4e-6,
            distance: 0.1,
            ..Params::default()
        };
        let sim = run(&p).unwrap();
        let (half_x, _) = p.pattern_half_width();
        let count = std::cell::Cell::new(0);
        let errors = compare_field(&sim, 1, |x, y| {
            assert!(x.abs() <= half_x && y == 0.0);
            count.set(count.get() + 1);
            Complex::ZERO
        });
        assert_eq!(errors.field, f64::INFINITY);
        assert_eq!(count.get(), 2 * (half_x / p.dx).floor() as usize + 1);
    }
}
