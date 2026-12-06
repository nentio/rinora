//! Sampled complex scalar fields and the light source.

use super::complex::Complex;

/// Uniform sampling of the transverse plane: `nx × ny` samples with spacing `dx`, `dy`.
///
/// Sample `(i, j)` sits at `x = (j − nx/2)·dx`, `y = (i − ny/2)·dy`, so the optical
/// axis `x = y = 0` falls on a sample. A grid with `ny == 1` models a field that does
/// not vary along `y` (a 1-D problem); its `dy` is then unused.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
}

impl Grid {
    pub fn len(&self) -> usize {
        self.nx * self.ny
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// `true` when the field is invariant along `y`.
    pub fn is_1d(&self) -> bool {
        self.ny == 1
    }

    /// Width of the computational window along `x`, `nx·dx` (m).
    pub fn width(&self) -> f64 {
        self.nx as f64 * self.dx
    }

    /// Height of the computational window along `y`, `ny·dy` (m).
    pub fn height(&self) -> f64 {
        self.ny as f64 * self.dy
    }

    /// `x` coordinate of column `j` (m).
    pub fn x(&self, j: usize) -> f64 {
        (j as f64 - (self.nx / 2) as f64) * self.dx
    }

    /// `y` coordinate of row `i` (m); `0` on a 1-D grid.
    pub fn y(&self, i: usize) -> f64 {
        if self.is_1d() {
            return 0.0;
        }
        (i as f64 - (self.ny / 2) as f64) * self.dy
    }

    /// Index of the row through the optical axis, `y = 0`.
    pub fn axis_row(&self) -> usize {
        self.ny / 2
    }
}

/// A monochromatic scalar field `U(x, y)` sampled on a [`Grid`], stored row-major.
///
/// `U` is in √(W/m²) so that `|U|²` is an irradiance in W/m².
#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    pub grid: Grid,
    /// Vacuum wavelength (m).
    pub wavelength: f64,
    pub values: Vec<Complex>,
}

impl Field {
    /// Light source: a plane wave of the given amplitude travelling along `+z`
    /// (normal incidence), observed in the plane `z = 0`.
    pub fn plane_wave(grid: Grid, wavelength: f64, amplitude: f64) -> Self {
        Self {
            grid,
            wavelength,
            values: vec![Complex::new(amplitude, 0.0); grid.len()],
        }
    }

    /// Irradiance `|U|²` (W/m²) at every sample.
    pub fn intensity(&self) -> Vec<f64> {
        self.values.iter().map(|u| u.norm_sqr()).collect()
    }

    /// Phase `arg U` in `(-π, π]` at every sample.
    pub fn phase(&self) -> Vec<f64> {
        self.values.iter().map(|u| u.arg()).collect()
    }

    /// Optical power `∑|U|²·dx·dy` (W). On a 1-D grid this is the power per unit
    /// length along `y`, `∑|U|²·dx` (W/m).
    pub fn power(&self) -> f64 {
        let cell = if self.grid.is_1d() {
            self.grid.dx
        } else {
            self.grid.dx * self.grid.dy
        };
        self.values.iter().map(|u| u.norm_sqr()).sum::<f64>() * cell
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_is_centred_on_the_axis() {
        let grid = Grid {
            nx: 8,
            ny: 4,
            dx: 0.5,
            dy: 2.0,
        };
        assert_eq!(grid.x(0), -2.0);
        assert_eq!(grid.x(4), 0.0);
        assert_eq!(grid.x(7), 1.5);
        assert_eq!(grid.y(grid.axis_row()), 0.0);
        assert_eq!(grid.width(), 4.0);
        assert_eq!(grid.height(), 8.0);
        assert!(!grid.is_1d());

        let line = Grid {
            nx: 8,
            ny: 1,
            dx: 0.5,
            dy: f64::NAN,
        };
        assert!(line.is_1d());
        assert_eq!(line.y(0), 0.0);
    }

    #[test]
    fn plane_wave_has_uniform_intensity_and_expected_power() {
        let grid = Grid {
            nx: 16,
            ny: 8,
            dx: 1e-6,
            dy: 2e-6,
        };
        let field = Field::plane_wave(grid, 500e-9, 3.0);
        assert!(field.intensity().iter().all(|&i| i == 9.0));
        assert!(field.phase().iter().all(|&p| p == 0.0));
        let expected = 9.0 * grid.width() * grid.height();
        assert!((field.power() - expected).abs() < 1e-12 * expected);

        let line = Grid {
            nx: 16,
            ny: 1,
            dx: 1e-6,
            dy: 1.0,
        };
        let field = Field::plane_wave(line, 500e-9, 3.0);
        assert!((field.power() - 9.0 * line.width()).abs() < 1e-18);
    }
}
