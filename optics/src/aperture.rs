//! The double-slit aperture: an opaque, infinitely thin screen at `z = 0`
//! with two identical rectangular openings.

use crate::field::Field;

/// Two slits of width `width` (along x) and height `height` (along y), whose
/// centres sit at `x = ±separation/2`, `y = 0`. `height` may be
/// `f64::INFINITY` for the classic infinitely long slits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DoubleSlit {
    pub width: f64,
    pub separation: f64,
    pub height: f64,
}

impl DoubleSlit {
    /// Centres `x` of the two slits.
    pub fn centers(&self) -> [f64; 2] {
        [-self.separation / 2.0, self.separation / 2.0]
    }

    /// Fraction of the `dx × dx` pixel centred on `(x, y)` that is open.
    ///
    /// Area weighting (instead of a hard inside/outside test) represents
    /// slit edges that fall between samples, so the sampled aperture has the
    /// right open area for any pitch. For `ny = 1` grids pass `y = 0`; with
    /// an infinite height the y factor is exactly 1.
    pub fn transmittance(&self, x: f64, y: f64, dx: f64) -> f64 {
        let half = self.width / 2.0;
        let open_x: f64 = self
            .centers()
            .iter()
            .map(|c| open_fraction(x, dx, c - half, c + half))
            .sum();
        let open_y = open_fraction(y, dx, -self.height / 2.0, self.height / 2.0);
        open_x * open_y
    }

    /// Multiply the field by the aperture transmittance (Kirchhoff boundary
    /// conditions: the field is unchanged in the openings, zero elsewhere).
    pub fn apply(&self, field: &mut Field) {
        let g = field.grid;
        for j in 0..g.ny {
            for i in 0..g.nx {
                field.data[j * g.nx + i] =
                    field.data[j * g.nx + i].scale(self.transmittance(g.x(i), g.y(j), g.dx));
            }
        }
    }
}

/// Fraction of the pixel `[center − dx/2, center + dx/2]` covered by `[a, b]`.
///
/// Dividing by the rounded pixel length (not `dx`) makes a fully covered
/// pixel exactly 1.
fn open_fraction(center: f64, dx: f64, a: f64, b: f64) -> f64 {
    let (lo, hi) = (center - dx / 2.0, center + dx / 2.0);
    (hi.min(b) - lo.max(a)).max(0.0) / (hi - lo)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Grid;

    const SLIT: DoubleSlit = DoubleSlit {
        width: 20e-6,
        separation: 100e-6,
        height: 200e-6,
    };

    #[test]
    fn transmittance_inside_outside_and_on_edges() {
        let dx = 2e-6;
        assert_eq!(SLIT.transmittance(50e-6, 0.0, dx), 1.0);
        assert_eq!(SLIT.transmittance(-50e-6, 0.0, dx), 1.0);
        assert_eq!(SLIT.transmittance(0.0, 0.0, dx), 0.0);
        assert_eq!(SLIT.transmittance(50e-6, 150e-6, dx), 0.0);
        // A pixel centred on an edge is half open (up to rounding).
        assert!((SLIT.transmittance(60e-6, 0.0, dx) - 0.5).abs() < 1e-9);
        assert!((SLIT.transmittance(50e-6, 100e-6, dx) - 0.5).abs() < 1e-9);
    }

    #[test]
    fn infinite_height_is_open_for_every_y() {
        let slit = DoubleSlit {
            height: f64::INFINITY,
            ..SLIT
        };
        assert_eq!(slit.transmittance(50e-6, 1.0, 1e-6), 1.0);
    }

    #[test]
    fn sampled_open_area_matches_geometry_for_any_pitch() {
        // 3 µm does not divide the 20 µm slit width.
        let g = Grid {
            nx: 128,
            ny: 128,
            dx: 3e-6,
        };
        let mut f = Field::plane_wave(g, 1.0);
        SLIT.apply(&mut f);
        let open_area: f64 = f.data.iter().map(|u| u.re).sum::<f64>() * g.dx * g.dx;
        let exact = 2.0 * SLIT.width * SLIT.height;
        assert!((open_area - exact).abs() < 1e-9 * exact);
    }
}
