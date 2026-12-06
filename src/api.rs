//! Calls into the Tauri backend. The types mirror `src-tauri/src/commands.rs`.

use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(catch, js_namespace = ["window", "__TAURI__", "core"])]
    async fn invoke(cmd: &str, args: JsValue) -> Result<JsValue, JsValue>;
}

/// Simulation parameters in SI units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct SimulationRequest {
    pub wavelength: f64,
    pub amplitude: f64,
    pub slit_width: f64,
    pub slit_separation: f64,
    pub slit_height: f64,
    pub distance: f64,
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    pub band_limit: bool,
}

#[derive(Clone, Debug, Deserialize)]
pub struct SimulationResponse {
    pub map: Map,
    pub profile: Profile,
    pub diagnostics: Diagnostics,
    pub warnings: Vec<String>,
}

/// Screen maps, row-major, first row at `y_min`.
#[derive(Clone, Debug, Deserialize)]
pub struct Map {
    pub columns: usize,
    pub rows: usize,
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
    pub intensity: Vec<f32>,
    pub phase: Vec<f32>,
    pub relative_phase: Vec<f32>,
}

/// Screen quantities along `y = 0`.
#[derive(Clone, Debug, Deserialize)]
pub struct Profile {
    pub x: Vec<f64>,
    pub intensity: Vec<f64>,
    pub phase: Vec<f64>,
    pub relative_phase: Vec<f64>,
    pub fraunhofer: Vec<f64>,
    pub fresnel: Option<Vec<f64>>,
    pub exact: Option<Vec<f64>>,
}

#[derive(Clone, Debug, Deserialize)]
pub struct Diagnostics {
    pub fringe_spacing: f64,
    pub measured_fringe_spacing: Option<f64>,
    pub fresnel_number: f64,
    pub fraunhofer_distance: f64,
    pub power_ratio: f64,
    pub samples_per_slit: f64,
    pub window_x: f64,
    pub window_y: f64,
    pub elapsed_ms: f64,
}

#[derive(Serialize)]
struct Args {
    request: SimulationRequest,
}

/// Runs a simulation in the backend.
pub async fn simulate(request: SimulationRequest) -> Result<SimulationResponse, String> {
    let args = serde_wasm_bindgen::to_value(&Args { request }).map_err(|e| e.to_string())?;
    let value = invoke("simulate", args)
        .await
        .map_err(|e| e.as_string().unwrap_or_else(|| format!("{e:?}")))?;
    serde_wasm_bindgen::from_value(value).map_err(|e| e.to_string())
}
