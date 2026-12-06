//! Double-slit aperture.

use super::field::{Field, Grid};

/// Two identical, open rectangular slits in an opaque screen (thin-element model:
/// the screen multiplies the incident field by its transmittance).
///
/// The slits have width `width` along `x`, centres at `x = ±separation/2`, and
/// height `height` along `y` centred on `y = 0`. On a 1-D grid the slits are
/// infinitely long and `height` is ignored.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DoubleSlit {
    pub width: f64,
    pub separation: f64,
    pub height: f64,
}

impl DoubleSlit {
    /// Amplitude transmittance of every sample, in `[0, 1]`.
    ///
    /// Each sample gets the open fraction of its cell, so a slit edge that cuts a
    /// cell is represented by a partial value instead of being snapped to the grid.
    pub fn transmittance(&self, grid: &Grid) -> Vec<f64> {
        let half = self.width / 2.0;
        let open_x: Vec<f64> = (0..grid.nx)
            .map(|j| {
                let x = grid.x(j);
                let (lo, hi) = (x - grid.dx / 2.0, x + grid.dx / 2.0);
                let centre = self.separation / 2.0;
                (overlap(lo, hi, -centre - half, -centre + half)
                    + overlap(lo, hi, centre - half, centre + half))
                    / grid.dx
            })
            .collect();
        let open_y: Vec<f64> = (0..grid.ny)
            .map(|i| {
                if grid.is_1d() {
                    return 1.0;
                }
                let y = grid.y(i);
                overlap(
                    y - grid.dy / 2.0,
                    y + grid.dy / 2.0,
                    -self.height / 2.0,
                    self.height / 2.0,
                ) / grid.dy
            })
            .collect();
        open_y
            .iter()
            .flat_map(|ty| open_x.iter().map(move |tx| tx * ty))
            .collect()
    }

    /// Multiplies `field` by the transmittance.
    pub fn apply(&self, field: &mut Field) {
        for (u, t) in field.values.iter_mut().zip(self.transmittance(&field.grid)) {
            *u = *u * t;
        }
    }
}

/// Length of the intersection of `[a0, a1]` and `[b0, b1]`.
fn overlap(a0: f64, a1: f64, b0: f64, b1: f64) -> f64 {
    (a1.min(b1) - a0.max(b0)).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn open_area_equals_slit_area() {
        // Edges deliberately not aligned with cell boundaries.
        let slits = DoubleSlit {
            width: 13.3e-6,
            separation: 61.7e-6,
            height: 41.1e-6,
        };
        let grid = Grid {
            nx: 256,
            ny: 128,
            dx: 1e-6,
            dy: 1e-6,
        };
        let t = slits.transmittance(&grid);
        let area: f64 = t.iter().sum::<f64>() * grid.dx * grid.dy;
        let expected = 2.0 * slits.width * slits.height;
        assert!((area - expected).abs() < 1e-9 * expected);
        assert!(t.iter().all(|&v| (0.0..=1.0).contains(&v)));
    }

    #[test]
    fn one_dimensional_profile() {
        let slits = DoubleSlit {
            width: 2.0,
            separation: 6.0,
            height: 0.0,
        };
        let grid = Grid {
            nx: 16,
            ny: 1,
            dx: 1.0,
            dy: 1.0,
        };
        let t = slits.transmittance(&grid);
        // Slits cover [-4, -2] and [2, 4]; samples sit at x = j − 8.
        let expected = [
            0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 0.5, 0.0, 0.0, 0.0, 0.5, 1.0, 0.5, 0.0, 0.0, 0.0,
        ];
        assert_eq!(t, expected);
    }

    #[test]
    fn apply_blocks_light_outside_slits() {
        let slits = DoubleSlit {
            width: 2.0,
            separation: 6.0,
            height: 0.0,
        };
        let grid = Grid {
            nx: 16,
            ny: 1,
            dx: 1.0,
            dy: 1.0,
        };
        let mut field = Field::plane_wave(grid, 1.0, 2.0);
        slits.apply(&mut field);
        assert_eq!(field.values[8].abs(), 0.0);
        assert_eq!(field.values[11].abs(), 2.0);
        assert!((field.power() - 4.0 * 2.0 * (1.0 + 0.25 + 0.25)).abs() < 1e-15);
    }
}
