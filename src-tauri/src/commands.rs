//! Tauri commands: translate between the UI's JSON and the optics engine.

use crate::optics::analytic::{fraunhofer_intensity, fresnel_field, rayleigh_sommerfeld_field};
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

/// Screen quantities along `y = 0`, with reference solutions at the same points.
#[derive(Debug, Serialize)]
struct Profile {
    x: Vec<f64>,
    intensity: Vec<f64>,
    phase: Vec<f64>,
    relative_phase: Vec<f64>,
    fraunhofer: Vec<f64>,
    fresnel: Vec<f64>,
    /// Rayleigh–Sommerfeld irradiance; 1-D only.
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
    let elapsed_ms = start.elapsed().as_secs_f64() * 1e3;
    let grid = sim.screen.grid;
    Ok(SimulationResponse {
        map: map(&sim),
        profile: profile(&sim),
        diagnostics: Diagnostics {
            fringe_spacing: params.fringe_spacing(),
            measured_fringe_spacing: sim.measured_fringe_spacing(),
            fresnel_number: params.fresnel_number(),
            fraunhofer_distance: params.fraunhofer_distance(),
            power_ratio: sim.power_ratio(),
            samples_per_slit: params.slit_width / params.dx,
            window_x: grid.width(),
            window_y: if grid.is_1d() { 0.0 } else { grid.height() },
            elapsed_ms,
        },
        warnings: sim.warnings(),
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
    let stride = grid.nx.div_ceil(PROFILE_POINTS);
    let columns: Vec<usize> = (0..grid.nx).step_by(stride).collect();
    let x: Vec<f64> = columns.iter().map(|&j| grid.x(j)).collect();
    let u: Vec<Complex> = columns
        .iter()
        .map(|&j| sim.screen.values[row + j])
        .collect();
    let k = 2.0 * PI / p.wavelength;
    Profile {
        intensity: u.iter().map(|u| u.norm_sqr()).collect(),
        phase: u.iter().map(|u| u.arg()).collect(),
        relative_phase: u
            .iter()
            .zip(&x)
            .map(|(&u, &x)| relative_phase(sim, u, x, 0.0))
            .collect(),
        fraunhofer: x.iter().map(|&x| fraunhofer_intensity(p, x, 0.0)).collect(),
        fresnel: x
            .iter()
            .map(|&x| fresnel_field(p, x, 0.0).norm_sqr())
            .collect(),
        exact: (grid.is_1d() && k * p.distance >= 100.0).then(|| {
            x.iter()
                .map(|&x| rayleigh_sommerfeld_field(p, x).norm_sqr())
                .collect()
        }),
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
        assert_eq!(response.profile.x.len(), 2048);
        assert!(response.profile.exact.is_none());
        assert!((response.map.x_max - response.map.x_min - 4096.0 * 4e-6).abs() < 1e-12);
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
    fn invalid_parameters_become_an_error_message() {
        let err = respond(&Params {
            nx: 1000,
            ..Params::default()
        })
        .unwrap_err();
        assert!(err.contains("power of two"));
    }
}
