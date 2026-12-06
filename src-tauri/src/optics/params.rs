//! Physical and numerical parameters of a double-slit simulation.

use super::aperture::DoubleSlit;
use super::field::Grid;

/// Largest number of samples accepted, to bound memory (16 bytes per sample, a few copies).
pub const MAX_SAMPLES: usize = 1 << 22;

/// Everything needed to run one simulation. Lengths in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    /// Vacuum wavelength `λ`.
    pub wavelength: f64,
    /// Amplitude `A₀` of the incident plane wave (√(W/m²)); the incident irradiance is `A₀²`.
    pub amplitude: f64,
    /// Slit width `a`.
    pub slit_width: f64,
    /// Centre-to-centre slit separation `d`.
    pub slit_separation: f64,
    /// Slit height `h`; ignored on a 1-D grid (`ny == 1`), where the slits are infinitely long.
    pub slit_height: f64,
    /// Slit-to-screen distance `z`.
    pub distance: f64,
    /// Samples along `x`; a power of two.
    pub nx: usize,
    /// Samples along `y`; a power of two, `1` for a 1-D simulation.
    pub ny: usize,
    /// Sample spacing along `x`.
    pub dx: f64,
    /// Sample spacing along `y`; ignored when `ny == 1`.
    pub dy: f64,
    /// Apply the band limit of [`super::propagation::band_limit_frequency`].
    pub band_limit: bool,
}

impl Default for Params {
    /// A He-Ne laser on a classic double slit, screen in the far field, 1-D model.
    fn default() -> Self {
        Self {
            wavelength: 632.8e-9,
            amplitude: 1.0,
            slit_width: 50e-6,
            slit_separation: 250e-6,
            slit_height: 500e-6,
            distance: 0.5,
            nx: 32768,
            ny: 1,
            dx: 1e-6,
            dy: 4e-6,
            band_limit: true,
        }
    }
}

impl Params {
    /// Checks that the parameters describe a valid, computable problem.
    pub fn validate(&self) -> Result<(), String> {
        let positive = |name: &str, value: f64| {
            if value.is_finite() && value > 0.0 {
                Ok(())
            } else {
                Err(format!(
                    "{name} must be a positive finite number, got {value}"
                ))
            }
        };
        positive("wavelength", self.wavelength)?;
        positive("amplitude", self.amplitude)?;
        positive("slit width", self.slit_width)?;
        positive("slit separation", self.slit_separation)?;
        positive("distance", self.distance)?;
        positive("dx", self.dx)?;
        for (name, n) in [("nx", self.nx), ("ny", self.ny)] {
            if !n.is_power_of_two() {
                return Err(format!("{name} must be a power of two, got {n}"));
            }
        }
        if self.nx < 2 {
            return Err("nx must be at least 2".into());
        }
        if self.nx.saturating_mul(self.ny) > MAX_SAMPLES {
            return Err(format!("nx × ny must not exceed {MAX_SAMPLES}"));
        }
        if self.slit_separation <= self.slit_width {
            return Err("slit separation must exceed the slit width, or the slits merge".into());
        }
        // The cells cover [−L/2 − dx/2, L/2 − dx/2] (see `Grid`), so a centred opening
        // of width w fits only if w/2 ≤ L/2 − dx/2.
        let aperture = self.slit_separation + self.slit_width;
        let room_x = self.grid().width() - self.dx;
        if aperture > room_x {
            return Err(format!(
                "the slits (d + a = {aperture:e} m) do not fit in the window \
                 (at most nx·dx − dx = {room_x:e} m)"
            ));
        }
        if self.ny > 1 {
            positive("slit height", self.slit_height)?;
            positive("dy", self.dy)?;
            let room_y = self.grid().height() - self.dy;
            if self.slit_height > room_y {
                return Err(format!(
                    "the slit height ({:e} m) does not fit in the window \
                     (at most ny·dy − dy = {room_y:e} m)",
                    self.slit_height
                ));
            }
        }
        Ok(())
    }

    pub fn grid(&self) -> Grid {
        Grid {
            nx: self.nx,
            ny: self.ny,
            dx: self.dx,
            dy: self.dy,
        }
    }

    pub fn slits(&self) -> DoubleSlit {
        DoubleSlit {
            width: self.slit_width,
            separation: self.slit_separation,
            height: self.slit_height,
        }
    }

    /// Far-field fringe period on the screen, `λz/d`.
    pub fn fringe_spacing(&self) -> f64 {
        self.wavelength * self.distance / self.slit_separation
    }

    /// Distance beyond which the Fraunhofer approximation holds, `(d + a)²/λ`
    /// (the screen is in the far field when `z ≫` this).
    pub fn fraunhofer_distance(&self) -> f64 {
        let extent = self.slit_separation + self.slit_width;
        extent * extent / self.wavelength
    }

    /// Half-widths `(X, Y)` of the screen region holding the first two diffraction
    /// lobes of each slit: `X = (d + a)/2 + 2λz/a`, `Y = h/2 + 2λz/h` (`0` in 1-D).
    pub fn pattern_half_width(&self) -> (f64, f64) {
        let lobes = |opening: f64| opening / 2.0 + 2.0 * self.wavelength * self.distance / opening;
        let x = self.slit_separation / 2.0 + lobes(self.slit_width);
        let y = if self.ny > 1 {
            lobes(self.slit_height)
        } else {
            0.0
        };
        (x, y)
    }

    /// Fresnel number of the whole aperture, `(d + a)²/(λz)`; `≪ 1` in the far field.
    pub fn fresnel_number(&self) -> f64 {
        self.fraunhofer_distance() / self.distance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_is_valid() {
        assert_eq!(Params::default().validate(), Ok(()));
    }

    #[test]
    fn rejects_invalid_parameters() {
        let ok = Params::default();
        let cases = [
            Params {
                wavelength: 0.0,
                ..ok
            },
            Params {
                distance: f64::NAN,
                ..ok
            },
            Params { dx: -1e-6, ..ok },
            Params { nx: 1000, ..ok },
            Params { nx: 1, ..ok },
            Params { ny: 3, ..ok },
            Params {
                nx: 1 << 12,
                ny: 1 << 11,
                ..ok
            },
            Params {
                slit_separation: 40e-6,
                ..ok
            },
            Params { nx: 64, ..ok },
            Params {
                ny: 64,
                slit_height: 0.0,
                ..ok
            },
            Params {
                ny: 64,
                dy: 4e-6,
                slit_height: 300e-6,
                ..ok
            },
        ];
        for p in cases {
            assert!(p.validate().is_err(), "{p:?}");
        }
        // The slits must fit inside the cells, which end at L/2 − dx/2 on the right.
        let tight = Params {
            nx: 256,
            dx: 1e-6,
            slit_width: 50e-6,
            slit_separation: 205.5e-6,
            ..ok
        };
        assert!(tight.validate().is_err());
        let fits = Params {
            slit_separation: 204.5e-6,
            ..tight
        };
        assert_eq!(fits.validate(), Ok(()));
        let open: f64 = fits.slits().transmittance(&fits.grid()).iter().sum();
        assert!((open * fits.dx - 2.0 * fits.slit_width).abs() < 1e-18);
        // The slit height and dy only matter in 2-D.
        assert_eq!(
            Params {
                slit_height: 0.0,
                dy: 0.0,
                ..ok
            }
            .validate(),
            Ok(())
        );
    }

    #[test]
    fn derived_quantities() {
        let p = Params {
            wavelength: 500e-9,
            slit_width: 50e-6,
            slit_separation: 150e-6,
            distance: 2.0,
            ..Params::default()
        };
        assert!((p.fringe_spacing() - 500e-9 * 2.0 / 150e-6).abs() < 1e-15);
        assert!((p.fraunhofer_distance() - 0.08).abs() < 1e-15);
        assert!((p.fresnel_number() - 0.04).abs() < 1e-15);
        let (x, y) = p.pattern_half_width();
        assert!((x - (100e-6 + 2.0 * 500e-9 * 2.0 / 50e-6)).abs() < 1e-15);
        assert_eq!(y, 0.0);
    }
}
