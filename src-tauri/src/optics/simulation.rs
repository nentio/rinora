//! The double-slit experiment end to end: source → slits → propagation → screen.

use super::field::Field;
use super::params::Params;
use super::propagation::propagate;
use std::collections::VecDeque;

/// Result of one run.
#[derive(Clone, Debug)]
pub struct Simulation {
    pub params: Params,
    /// Field just behind the slits (`z = 0⁺`).
    pub aperture: Field,
    /// Field on the screen (`z = distance`).
    pub screen: Field,
}

/// Runs the simulation: a plane wave hits the double slit and the transmitted field
/// is propagated to the screen with the angular spectrum method.
pub fn run(params: &Params) -> Result<Simulation, String> {
    params.validate()?;
    let mut aperture = Field::plane_wave(params.grid(), params.wavelength, params.amplitude);
    params.slits().apply(&mut aperture);
    let screen = propagate(&aperture, params.distance, params.band_limit);
    Ok(Simulation {
        params: *params,
        aperture,
        screen,
    })
}

impl Simulation {
    /// Screen irradiance (W/m²) along the `x` axis (`y = 0`).
    pub fn axis_profile(&self) -> Vec<f64> {
        let grid = self.screen.grid;
        let row = grid.axis_row() * grid.nx;
        self.screen.values[row..row + grid.nx]
            .iter()
            .map(|u| u.norm_sqr())
            .collect()
    }

    /// Power on the screen divided by the power through the slits. It is `1` up to
    /// rounding unless the band limit removed light heading out of the window.
    pub fn power_ratio(&self) -> f64 {
        self.screen.power() / self.aperture.power()
    }

    /// Mean distance between adjacent dark fringes on the axis profile in the inner
    /// half of the central diffraction lobe, `|x| < λz/(2a)`. `None` if fewer than two
    /// are found.
    ///
    /// Dark fringes are used because, in the far field, they are the zeros of the
    /// interference term `cos²(πdx/λz)` and sit exactly at `(m + ½)·λz/d`, whereas the
    /// single-slit envelope pulls the bright maxima slightly towards the axis.
    ///
    /// A dark fringe is a sample that is the smallest within half a predicted period
    /// `Λ = λz/d` on either side, so ripples much finer than the fringes (such as
    /// discretisation error) are not mistaken for fringes. Its position is refined by a
    /// least-squares cubic through the samples within `Λ/8` on either side.
    pub fn measured_fringe_spacing(&self) -> Option<f64> {
        let p = &self.params;
        let grid = self.screen.grid;
        let profile = self.axis_profile();
        let period = p.fringe_spacing() / grid.dx;
        let fit = (period / 8.0).round().max(2.0);
        let search = (period / 2.0).round().max(fit) as usize;
        let fit = fit as usize;
        let half_lobe = 0.5 * p.wavelength * p.distance / p.slit_width;
        let window_minimum = sliding_minimum(&profile, search);

        let minima: Vec<f64> = (search..grid.nx.saturating_sub(search))
            .filter(|&j| grid.x(j).abs() < half_lobe)
            .filter(|&j| profile[j] == window_minimum[j] && profile[j - search] > profile[j])
            .map(|j| grid.x(j) + cubic_minimum(&profile[j - fit..=j + fit]) * grid.dx)
            .collect();
        match minima.as_slice() {
            [first, .., last] => Some((last - first) / (minima.len() - 1) as f64),
            _ => None,
        }
    }

    /// Plain-language warnings about sampling choices that make the result unreliable.
    pub fn warnings(&self) -> Vec<String> {
        let p = &self.params;
        let grid = self.screen.grid;
        let mut warnings = Vec::new();
        if p.slit_width < 4.0 * p.dx {
            warnings.push(format!(
                "Each slit spans only {:.1} samples along x; use dx ≤ a/4.",
                p.slit_width / p.dx
            ));
        }
        if !grid.is_1d() && p.slit_height < 4.0 * p.dy {
            warnings.push(format!(
                "Each slit spans only {:.1} samples along y; use dy ≤ h/4.",
                p.slit_height / p.dy
            ));
        }
        if p.fringe_spacing() < 4.0 * p.dx {
            warnings.push("Far-field fringes are narrower than 4 samples; reduce dx.".into());
        }
        // The window should hold the first two diffraction lobes of each slit.
        let (reach_x, reach_y) = p.pattern_half_width();
        if grid.width() / 2.0 < reach_x {
            warnings.push(format!(
                "The window ±nx·dx/2 does not contain the first two diffraction lobes \
                 (±{reach_x:.3e} m along x); enlarge nx·dx."
            ));
        }
        if !grid.is_1d() && grid.height() / 2.0 < reach_y {
            warnings.push(format!(
                "The window ±ny·dy/2 does not contain the first two diffraction lobes \
                 (±{reach_y:.3e} m along y); enlarge ny·dy."
            ));
        }
        // Without the band limit, H is sampled at the Nyquist rate only for z ≤ n·d²/λ.
        let mut axes = vec![("x", "nx·dx²/λ", grid.width() * p.dx)];
        if !grid.is_1d() {
            axes.push(("y", "ny·dy²/λ", grid.height() * p.dy));
        }
        for (axis, formula, extent) in axes {
            let critical = extent / p.wavelength;
            if !p.band_limit && p.distance > critical {
                warnings.push(format!(
                    "z exceeds {formula} = {critical:.3e} m, so the transfer function is \
                     under-sampled along {axis} and light wraps around the window. Enable \
                     the band limit or enlarge the window."
                ));
            }
        }
        warnings
    }
}

/// `minimum[j]` is the smallest of `values[j − half ..= j + half]` for every `j` whose
/// window fits inside `values`, and `+∞` elsewhere. One pass with a monotonic deque,
/// so the cost does not grow with the window.
fn sliding_minimum(values: &[f64], half: usize) -> Vec<f64> {
    // A wider window than the data never fits; clamping keeps 2·half + 1 finite.
    let width = 2 * half.min(values.len()) + 1;
    let mut minimum = vec![f64::INFINITY; values.len()];
    // Indices of the current window whose values increase from front to back.
    let mut candidates = VecDeque::new();
    for (i, &v) in values.iter().enumerate() {
        while candidates.back().is_some_and(|&b| values[b] >= v) {
            candidates.pop_back();
        }
        candidates.push_back(i);
        if candidates[0] + width <= i {
            candidates.pop_front();
        }
        if i + 1 >= width {
            minimum[i - half] = values[candidates[0]];
        }
    }
    minimum
}

/// Offset, in samples from the centre of `values` (odd length ≥ 5), of the local minimum
/// of the least-squares cubic `y = c₀ + c₁t + c₂t² + c₃t³` through `values` at
/// `t = −q, …, q`; `0` if the cubic has no minimum. The cubic term absorbs the
/// asymmetry that a sloping envelope adds around a dark fringe, which would bias the
/// vertex of a parabola.
fn cubic_minimum(values: &[f64]) -> f64 {
    let q = (values.len() / 2) as f64;
    let mut s = [0.0; 7]; // Σ tᵏ
    let mut y = [0.0; 4]; // Σ tᵏ·v
    for (i, &v) in values.iter().enumerate() {
        let t = i as f64 - q;
        let mut tk = 1.0;
        for k in 0..7 {
            s[k] += tk;
            if k < 4 {
                y[k] += tk * v;
            }
            tk *= t;
        }
    }
    // Odd moments of the symmetric abscissae vanish, so the normal equations split
    // into one system for (c₀, c₂) and one for (c₁, c₃).
    let c2 = (s[0] * y[2] - s[2] * y[0]) / (s[0] * s[4] - s[2] * s[2]);
    let det = s[2] * s[6] - s[4] * s[4];
    let c1 = (s[6] * y[1] - s[4] * y[3]) / det;
    let c3 = (s[2] * y[3] - s[4] * y[1]) / det;
    // The root of c₁ + 2c₂t + 3c₃t² with positive curvature, written so that it stays
    // accurate as c₃ → 0.
    let discriminant = c2 * c2 - 3.0 * c1 * c3;
    let denominator = c2 + discriminant.max(0.0).sqrt();
    let offset = -c1 / denominator;
    if discriminant >= 0.0 && denominator > 0.0 && offset.is_finite() {
        offset
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn far_field_fringes_have_the_textbook_spacing() {
        let p = Params::default();
        let sim = run(&p).unwrap();
        let measured = sim.measured_fringe_spacing().unwrap();
        // The default screen is at Fresnel number ≈ 0.3, not yet deep in the far field.
        assert!((measured / p.fringe_spacing() - 1.0).abs() < 5e-3);
        assert!(sim.warnings().is_empty(), "{:?}", sim.warnings());
        // A few percent is diffracted beyond the window and removed by the band limit.
        assert!(sim.power_ratio() > 0.95);
    }

    #[test]
    fn two_dimensional_run_keeps_the_power() {
        let p = Params {
            distance: 0.05,
            nx: 1024,
            ny: 256,
            dx: 8e-6,
            dy: 8e-6,
            slit_width: 50e-6,
            slit_height: 400e-6,
            ..Params::default()
        };
        let sim = run(&p).unwrap();
        assert_eq!(sim.axis_profile().len(), 1024);
        assert!(sim.power_ratio() > 0.99 && sim.power_ratio() <= 1.0 + 1e-12);
    }

    #[test]
    fn warns_about_poor_sampling() {
        let p = Params {
            dx: 20e-6,
            nx: 1024,
            band_limit: false,
            distance: 5.0,
            ..Params::default()
        };
        let warnings = run(&p).unwrap().warnings();
        assert!(warnings.iter().any(|w| w.contains("samples along x")));
        assert!(warnings.iter().any(|w| w.contains("under-sampled")));

        let p = Params {
            nx: 1024,
            ..Params::default()
        };
        let warnings = run(&p).unwrap().warnings();
        assert!(warnings.iter().any(|w| w.contains("diffraction lobes")));

        // 2-D, x well sampled, y not: ny·dy²/λ ≈ 0.4 mm < z = 1 mm < nx·dx²/λ.
        let p = Params {
            wavelength: 633e-9,
            slit_width: 8e-6,
            slit_height: 8e-6,
            slit_separation: 60e-6,
            distance: 1e-3,
            nx: 4096,
            ny: 1024,
            dx: 1e-6,
            dy: 0.5e-6,
            band_limit: false,
            ..Params::default()
        };
        let warnings = run(&p).unwrap().warnings();
        assert!(warnings.iter().any(|w| w.contains("under-sampled along y")));
        assert!(!warnings.iter().any(|w| w.contains("under-sampled along x")));
    }

    #[test]
    fn sliding_minimum_matches_brute_force() {
        let values: Vec<f64> = (0..200).map(|i| ((i * 37 % 101) as f64).sin()).collect();
        for half in [0, 1, 5, 40, 99, 100, 200, usize::MAX] {
            let fast = sliding_minimum(&values, half);
            for (j, &m) in fast.iter().enumerate() {
                let expected = if j >= half && j + half < values.len() {
                    values[j - half..=j + half]
                        .iter()
                        .copied()
                        .fold(f64::INFINITY, f64::min)
                } else {
                    f64::INFINITY
                };
                assert_eq!(m, expected, "half = {half}, j = {j}");
            }
        }
    }

    #[test]
    fn cubic_minimum_is_exact_for_a_cubic() {
        let values: Vec<f64> = (-4..=4)
            .map(|t| {
                let u = t as f64 - 0.3;
                2.0 + u * u + 0.05 * u.powi(3)
            })
            .collect();
        assert!((cubic_minimum(&values) - 0.3).abs() < 1e-12);
        assert_eq!(cubic_minimum(&[5.0, 4.0, 3.0, 2.0, 1.0]), 0.0);
        assert_eq!(cubic_minimum(&[1.0, 2.0, 3.0, 2.0, 1.0]), 0.0);
    }

    #[test]
    fn one_dimensional_run_ignores_dy() {
        let p = Params {
            nx: 4096,
            dx: 4e-6,
            distance: 0.1,
            ..Params::default()
        };
        let reference = run(&p).unwrap().screen.values;
        for dy in [0.0, f64::NAN, -1.0] {
            assert_eq!(run(&Params { dy, ..p }).unwrap().screen.values, reference);
        }
    }

    #[test]
    fn invalid_parameters_are_reported() {
        assert!(
            run(&Params {
                nx: 1000,
                ..Params::default()
            })
            .is_err()
        );
    }
}
