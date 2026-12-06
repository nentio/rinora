//! Tauri commands: translate between the UI's JSON and the optics engine.

use crate::optics::analytic::{
    MIN_KZ, fraunhofer_intensity, fresnel_field, rayleigh_sommerfeld_field,
};
use crate::optics::complex::Complex;
use crate::optics::params::Params;
use crate::optics::simulation::{Simulation, run};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::time::Instant;

/// Largest map sent to the UI; larger grids are reduced in blocks.
const MAP_COLUMNS: usize = 512;
const MAP_ROWS: usize = 256;
/// Largest number of points in the axis profile.
const PROFILE_POINTS: usize = 2048;
/// The profile spans this multiple of the diffraction pattern's half-width (within
/// the window), so a large window does not dilute the fringes when reduced.
const PROFILE_SPAN: f64 = 1.5;

/// Simulation parameters as sent by the UI, in SI units (see [`Params`]).
#[derive(Debug, Deserialize)]
pub struct SimulationRequest {
    wavelength: f64,
    amplitude: f64,
    slit_width: f64,
    slit_separation: f64,
    slit_height: f64,
    distance: f64,
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
    band_limit: bool,
}

#[derive(Debug, Serialize)]
pub struct SimulationResponse {
    map: Map,
    profile: Profile,
    diagnostics: Diagnostics,
    warnings: Vec<String>,
}

/// Screen maps, row-major, `rows × columns`, first row at `y_min`.
#[derive(Debug, Serialize)]
struct Map {
    columns: usize,
    rows: usize,
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
    /// Irradiance (W/m²), averaged over each block of samples.
    intensity: Vec<f32>,
    /// `arg U` (rad) at the centre sample of each block.
    phase: Vec<f32>,
    /// `arg(U·e^{−ikr})` (rad): phase relative to a spherical (cylindrical in 1-D) wave
    /// from the centre of the slits, `r = √(x² + y² + z²)`.
    relative_phase: Vec<f32>,
}

/// Screen quantities along `y = 0` over the diffraction pattern (see
/// [`PROFILE_SPAN`]), with reference solutions at the same points.
#[derive(Debug, Serialize)]
struct Profile {
    x: Vec<f64>,
    intensity: Vec<f64>,
    phase: Vec<f64>,
    relative_phase: Vec<f64>,
    fraunhofer: Vec<f64>,
    /// Fresnel irradiance; `None` if too costly to evaluate
    /// (see [`crate::optics::analytic::MAX_PANELS`]).
    fresnel: Option<Vec<f64>>,
    /// Rayleigh–Sommerfeld irradiance; 1-D only, `None` if not computable.
    exact: Option<Vec<f64>>,
}

#[derive(Debug, Serialize)]
struct Diagnostics {
    /// `λz/d` (m).
    fringe_spacing: f64,
    measured_fringe_spacing: Option<f64>,
    fresnel_number: f64,
    fraunhofer_distance: f64,
    power_ratio: f64,
    samples_per_slit: f64,
    window_x: f64,
    window_y: f64,
    /// Time to compute the whole response, references included.
    elapsed_ms: f64,
}

impl From<SimulationRequest> for Params {
    fn from(r: SimulationRequest) -> Self {
        Params {
            wavelength: r.wavelength,
            amplitude: r.amplitude,
            slit_width: r.slit_width,
            slit_separation: r.slit_separation,
            slit_height: r.slit_height,
            distance: r.distance,
            nx: r.nx,
            ny: r.ny,
            dx: r.dx,
            dy: r.dy,
            band_limit: r.band_limit,
        }
    }
}

/// Runs a simulation off the UI thread.
#[tauri::command]
pub async fn simulate(request: SimulationRequest) -> Result<SimulationResponse, String> {
    tauri::async_runtime::spawn_blocking(move || respond(&request.into()))
        .await
        .map_err(|e| e.to_string())?
}

fn respond(params: &Params) -> Result<SimulationResponse, String> {
    let start = Instant::now();
    let sim = run(params)?;
    let grid = sim.screen.grid;
    let map = map(&sim);
    let profile = profile(&sim);
    let mut warnings = sim.warnings();
    let oscillates = "its integral oscillates too fast to evaluate (z is very small \
                      compared with the window)";
    if profile.fresnel.is_none() {
        warnings.push(format!("The Fresnel reference is not shown: {oscillates}."));
    }
    if grid.is_1d() && profile.exact.is_none() {
        let reason = if 2.0 * std::f64::consts::PI / params.wavelength * params.distance < MIN_KZ {
            "it needs kz ≥ 100, i.e. z of at least about 16 wavelengths"
        } else {
            oscillates
        };
        warnings.push(format!("The exact reference is not shown: {reason}."));
    }
    let diagnostics = Diagnostics {
        fringe_spacing: params.fringe_spacing(),
        measured_fringe_spacing: sim.measured_fringe_spacing(),
        fresnel_number: params.fresnel_number(),
        fraunhofer_distance: params.fraunhofer_distance(),
        power_ratio: sim.power_ratio(),
        samples_per_slit: params.slit_width / params.dx,
        window_x: grid.width(),
        window_y: if grid.is_1d() { 0.0 } else { grid.height() },
        // Everything above: simulation, display data, references and diagnostics.
        elapsed_ms: start.elapsed().as_secs_f64() * 1e3,
    };
    Ok(SimulationResponse {
        map,
        profile,
        diagnostics,
        warnings,
    })
}

/// Phase of `u` relative to a spherical wave from the slit centre.
fn relative_phase(sim: &Simulation, u: Complex, x: f64, y: f64) -> f64 {
    let k = 2.0 * PI / sim.params.wavelength;
    let r = (x * x + y * y + sim.params.distance.powi(2)).sqrt();
    (u * Complex::cis(-k * r)).arg()
}

fn map(sim: &Simulation) -> Map {
    let grid = sim.screen.grid;
    // nx and ny are powers of two, so the blocks tile the grid exactly.
    let (bx, by) = (grid.nx.div_ceil(MAP_COLUMNS), grid.ny.div_ceil(MAP_ROWS));
    let (columns, rows) = (grid.nx / bx, grid.ny / by);
    let mut intensity = Vec::with_capacity(columns * rows);
    let mut phase = Vec::with_capacity(columns * rows);
    let mut relative = Vec::with_capacity(columns * rows);
    for r in 0..rows {
        for c in 0..columns {
            let mut sum = 0.0;
            for i in r * by..(r + 1) * by {
                for j in c * bx..(c + 1) * bx {
                    sum += sim.screen.values[i * grid.nx + j].norm_sqr();
                }
            }
            intensity.push((sum / (bx * by) as f64) as f32);
            let (i, j) = (r * by + by / 2, c * bx + bx / 2);
            let u = sim.screen.values[i * grid.nx + j];
            phase.push(u.arg() as f32);
            relative.push(relative_phase(sim, u, grid.x(j), grid.y(i)) as f32);
        }
    }
    let half_y = if grid.is_1d() { 0.0 } else { grid.dy / 2.0 };
    Map {
        columns,
        rows,
        x_min: grid.x(0) - grid.dx / 2.0,
        x_max: grid.x(grid.nx - 1) + grid.dx / 2.0,
        y_min: grid.y(0) - half_y,
        y_max: grid.y(grid.ny - 1) + half_y,
        intensity,
        phase,
        relative_phase: relative,
    }
}

fn profile(sim: &Simulation) -> Profile {
    let p = &sim.params;
    let grid = sim.screen.grid;
    let row = grid.axis_row() * grid.nx;
    let (half_x, _) = p.pattern_half_width();
    let reach = ((PROFILE_SPAN * half_x / grid.dx).floor() as usize).min(grid.nx / 2);
    let first = (grid.nx / 2).saturating_sub(reach);
    let last = (grid.nx / 2 + reach).min(grid.nx - 1);
    let stride = (last - first + 1).div_ceil(PROFILE_POINTS);
    let columns: Vec<usize> = (first..=last).step_by(stride).collect();
    let x: Vec<f64> = columns.iter().map(|&j| grid.x(j)).collect();
    let u: Vec<Complex> = columns
        .iter()
        .map(|&j| sim.screen.values[row + j])
        .collect();
    Profile {
        intensity: u.iter().map(|u| u.norm_sqr()).collect(),
        phase: u.iter().map(|u| u.arg()).collect(),
        relative_phase: u
            .iter()
            .zip(&x)
            .map(|(&u, &x)| relative_phase(sim, u, x, 0.0))
            .collect(),
        fraunhofer: x.iter().map(|&x| fraunhofer_intensity(p, x, 0.0)).collect(),
        // Collecting into `Option` stops at the first point that cannot be computed.
        fresnel: x
            .iter()
            .map(|&x| Some(fresnel_field(p, x, 0.0)?.norm_sqr()))
            .collect(),
        exact: if grid.is_1d() {
            x.iter()
                .map(|&x| Some(rayleigh_sommerfeld_field(p, x)?.norm_sqr()))
                .collect()
        } else {
            None
        },
        x,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn response_sizes_are_bounded() {
        let params = Params {
            nx: 4096,
            ny: 1024,
            dx: 4e-6,
            dy: 4e-6,
            distance: 0.05,
            ..Params::default()
        };
        let response = respond(&params).unwrap();
        assert_eq!((response.map.columns, response.map.rows), (512, 256));
        assert_eq!(response.map.intensity.len(), 512 * 256);
        // The profile covers 1.5× the pattern half-width, (0.15 + 1.27) mm here.
        let x = &response.profile.x;
        assert!(x.len() <= 2048);
        assert!((x[x.len() - 1] - 1.5 * params.pattern_half_width().0).abs() < 4e-6);
        assert!(response.profile.exact.is_none());
        assert!((response.map.x_max - response.map.x_min - 4096.0 * 4e-6).abs() < 1e-12);
    }

    #[test]
    fn profile_resolves_fringes_in_a_huge_window() {
        // A 4.2 m window: reducing the whole window to 2048 points would sample
        // every 2 mm, coarser than the 1.27 mm fringes.
        let params = Params {
            nx: 1 << 20,
            dx: 4e-6,
            ..Params::default()
        };
        let x = respond(&params).unwrap().profile.x;
        assert!(x[1] - x[0] <= params.fringe_spacing() / 4.0);
    }

    #[test]
    fn extreme_distances_give_a_full_profile() {
        for distance in [1e-9, 1e20] {
            let params = Params {
                nx: 4096,
                dx: 4e-6,
                distance,
                ..Params::default()
            };
            let x = respond(&params).unwrap().profile.x;
            assert!(x[0] < 0.0 && x[x.len() - 1] > 0.0, "z = {distance}");
        }
    }

    #[test]
    fn one_dimensional_response() {
        let response = respond(&Params::default()).unwrap();
        assert_eq!(response.map.rows, 1);
        assert_eq!(response.map.y_min, 0.0);
        assert!(response.profile.exact.is_some());
        assert!(response.diagnostics.measured_fringe_spacing.is_some());
    }

    #[test]
    fn skips_references_that_cannot_be_evaluated() {
        // Screen 0.1 mm behind the slits: the Fresnel kernel oscillates far too fast
        // at the window edge. Must return promptly rather than hang.
        let response = respond(&Params {
            distance: 1e-4,
            ..Params::default()
        })
        .unwrap();
        assert!(response.profile.fresnel.is_none());
        assert!(
            response
                .warnings
                .iter()
                .any(|w| w.contains("Fresnel reference"))
        );

        let response = respond(&Params {
            wavelength: 1e-300,
            ..Params::default()
        })
        .unwrap();
        assert!(response.profile.fresnel.is_none() && response.profile.exact.is_none());

        // Too close for the exact reference's Hankel expansion: say so, not "oscillates".
        let response = respond(&Params {
            wavelength: 500e-9,
            distance: 1e-9,
            ..Params::default()
        })
        .unwrap();
        let exact = response
            .warnings
            .iter()
            .find(|w| w.contains("exact reference"));
        assert!(
            exact.is_some_and(|w| w.contains("kz ≥ 100")),
            "{:?}",
            response.warnings
        );
    }

    #[test]
    fn invalid_parameters_become_an_error_message() {
        let err = respond(&Params {
            nx: 1000,
            ..Params::default()
        })
        .unwrap_err();
        assert!(err.contains("power of two"));
    }
}
