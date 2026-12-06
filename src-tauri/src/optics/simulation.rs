//! The double-slit experiment end to end: source → slits → propagation → screen.

use super::field::Field;
use super::params::Params;
use super::propagation::propagate;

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
    /// least-squares parabola through the samples within `Λ/8` on either side.
    pub fn measured_fringe_spacing(&self) -> Option<f64> {
        let p = &self.params;
        let grid = self.screen.grid;
        let profile = self.axis_profile();
        let period = p.fringe_spacing() / grid.dx;
        let search = (period / 2.0).round().max(1.0) as usize;
        let fit = (period / 8.0).round().max(1.0) as usize;
        let half_lobe = 0.5 * p.wavelength * p.distance / p.slit_width;

        let minima: Vec<f64> = (search..grid.nx.saturating_sub(search))
            .filter(|&j| grid.x(j).abs() < half_lobe)
            .filter(|&j| {
                let window = &profile[j - search..=j + search];
                window.iter().all(|&v| v >= profile[j]) && window[0] > profile[j]
            })
            .map(|j| grid.x(j) + parabola_vertex(&profile[j - fit..=j + fit]) * grid.dx)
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
        let lobes = |opening: f64| opening / 2.0 + 2.0 * p.wavelength * p.distance / opening;
        let reach_x = p.slit_separation / 2.0 + lobes(p.slit_width);
        if grid.width() / 2.0 < reach_x {
            warnings.push(format!(
                "The window ±nx·dx/2 does not contain the first two diffraction lobes \
                 (±{reach_x:.3e} m along x); enlarge nx·dx."
            ));
        }
        if !grid.is_1d() && grid.height() / 2.0 < lobes(p.slit_height) {
            warnings.push(format!(
                "The window ±ny·dy/2 does not contain the first two diffraction lobes \
                 (±{:.3e} m along y); enlarge ny·dy.",
                lobes(p.slit_height)
            ));
        }
        let critical = grid.width() * p.dx / p.wavelength;
        if !p.band_limit && p.distance > critical {
            warnings.push(format!(
                "z exceeds nx·dx²/λ = {critical:.3e} m, so the transfer function is \
                 under-sampled and light wraps around the window. Enable the band limit \
                 or enlarge the window."
            ));
        }
        warnings
    }
}

/// Offset, in samples from the centre of `values` (odd length), of the vertex of the
/// least-squares parabola `y = c₀ + c₁t + c₂t²` through `values` at `t = −q, …, q`.
fn parabola_vertex(values: &[f64]) -> f64 {
    let q = (values.len() / 2) as f64;
    let (mut s0, mut s2, mut s4) = (0.0, 0.0, 0.0);
    let (mut y0, mut y1, mut y2) = (0.0, 0.0, 0.0);
    for (i, &y) in values.iter().enumerate() {
        let t = i as f64 - q;
        s0 += 1.0;
        s2 += t * t;
        s4 += t.powi(4);
        y0 += y;
        y1 += t * y;
        y2 += t * t * y;
    }
    // Odd moments of the symmetric abscissae vanish, which decouples c₁ from c₀, c₂.
    let c1 = y1 / s2;
    let c2 = (s0 * y2 - s2 * y0) / (s0 * s4 - s2 * s2);
    if c2 == 0.0 { 0.0 } else { -c1 / (2.0 * c2) }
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
    }

    #[test]
    fn parabola_vertex_is_exact_for_a_parabola() {
        let values: Vec<f64> = (-3..=3).map(|t| 5.0 - (t as f64 - 0.3).powi(2)).collect();
        assert!((parabola_vertex(&values) - 0.3).abs() < 1e-12);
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
