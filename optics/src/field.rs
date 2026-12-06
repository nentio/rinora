//! Sampled scalar optical fields on a transverse plane.

use crate::complex::Complex;

/// A uniform `nx × ny` sampling grid with square pixels of pitch `dx` (m).
///
/// Sample `(i, j)` sits at `x = (i − nx/2)·dx`, `y = (j − ny/2)·dx`, so the
/// optical axis `x = y = 0` falls exactly on a sample. A grid with `ny = 1`
/// represents a field that is uniform (infinitely extended) along `y`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
}

impl Grid {
    pub fn x(&self, i: usize) -> f64 {
        (i as f64 - (self.nx / 2) as f64) * self.dx
    }

    pub fn y(&self, j: usize) -> f64 {
        (j as f64 - (self.ny / 2) as f64) * self.dx
    }

    /// Physical width `Lx = nx·dx` of the (periodic) computational window.
    pub fn width(&self) -> f64 {
        self.nx as f64 * self.dx
    }

    /// Physical height `Ly = ny·dx` of the (periodic) computational window.
    pub fn height(&self) -> f64 {
        self.ny as f64 * self.dx
    }

    pub fn len(&self) -> usize {
        self.nx * self.ny
    }
}

/// Complex amplitude `U(x, y)` on a grid, stored row-major
/// (`data[j * nx + i]`).
///
/// `U` is normalised so that `|U|²` is the irradiance in W/m² (the factor
/// `n·ε₀·c/2` is absorbed into the field's unit, √(W/m²)).
#[derive(Clone, Debug)]
pub struct Field {
    pub grid: Grid,
    pub data: Vec<Complex>,
}

impl Field {
    /// Monochromatic plane wave at normal incidence, `U(x, y, 0) = A₀`.
    ///
    /// This is the light source: an ideal, fully coherent, collimated beam
    /// whose phase reference is the plane `z = 0`.
    pub fn plane_wave(grid: Grid, amplitude: f64) -> Self {
        Field {
            grid,
            data: vec![Complex::new(amplitude, 0.0); grid.len()],
        }
    }

    /// Irradiance `I = |U|²` (W/m²) at every sample.
    pub fn intensity(&self) -> Vec<f64> {
        self.data.iter().map(|u| u.norm_sqr()).collect()
    }

    /// Wrapped phase `arg U` in `(-π, π]` at every sample.
    pub fn phase(&self) -> Vec<f64> {
        self.data.iter().map(|u| u.arg()).collect()
    }

    /// Total power `∫∫ |U|² dx dy` in W (per metre of `y` when `ny = 1`).
    pub fn power(&self) -> f64 {
        let pixel_area = if self.grid.ny == 1 {
            self.grid.dx
        } else {
            self.grid.dx * self.grid.dx
        };
        self.data.iter().map(|u| u.norm_sqr()).sum::<f64>() * pixel_area
    }

    /// The row `y = 0` (index `ny/2`), as used for intensity profiles.
    pub fn center_row(&self) -> &[Complex] {
        let j = self.grid.ny / 2;
        &self.data[j * self.grid.nx..(j + 1) * self.grid.nx]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_is_centred_on_the_axis() {
        let g = Grid {
            nx: 8,
            ny: 4,
            dx: 0.5,
        };
        assert_eq!(g.x(4), 0.0);
        assert_eq!(g.y(2), 0.0);
        assert_eq!(g.x(0), -2.0);
        assert_eq!(g.x(7), 1.5);
        assert_eq!(g.width(), 4.0);
        assert_eq!(g.height(), 2.0);

        let line = Grid { ny: 1, ..g };
        assert_eq!(line.y(0), 0.0);
    }

    #[test]
    fn plane_wave_intensity_phase_and_power() {
        let g = Grid {
            nx: 4,
            ny: 2,
            dx: 1e-3,
        };
        let f = Field::plane_wave(g, 2.0);
        assert!(f.intensity().iter().all(|&i| i == 4.0));
        assert!(f.phase().iter().all(|&p| p == 0.0));
        // 4 W/m² over a 4 mm × 2 mm window.
        assert!((f.power() - 4.0 * 8e-6).abs() < 1e-18);
        assert_eq!(f.center_row().len(), 4);
    }
}
