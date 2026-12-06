# Rinora

A proof of concept for optical simulation: Young's double-slit experiment computed
with the angular spectrum method, in a Tauri + Leptos desktop app.

* **Engine** (`src-tauri/src/optics/`): scalar wave optics in plain Rust, with no
  dependencies beyond `std`. It covers complex arithmetic, a radix-2 FFT, the
  plane-wave source, the double-slit aperture, angular-spectrum propagation, and
  analytic reference solutions. All quantities are `f64` in SI units, and the
  engine knows nothing about the UI.
* **Backend** (`src-tauri/src/commands.rs`): one Tauri command, `simulate`, that
  runs the engine and returns display-sized data.
* **UI** (`src/`): parameter form, setup schematic, screen intensity and phase
  maps, intensity and phase profiles with reference curves, and diagnostics.

The physics, numerics, validation results and limitations are described in
[docs/double-slit.md](docs/double-slit.md).

## Running

Prerequisites: Rust, the wasm target, [Trunk](https://trunkrs.dev) and the Tauri CLI.

```sh
rustup target add wasm32-unknown-unknown
cargo install trunk --locked
cargo install tauri-cli --version '^2' --locked

cargo tauri dev
```

## Testing and validation

```sh
cargo test -p rinora                                     # engine, physics checks, command
cargo test -p rinora-ui                                  # image encoding
cargo run --release -p rinora --example validation       # convergence report (Markdown)
```

The physics checks compare the simulation with the exact Rayleigh–Sommerfeld
solution, the Fresnel and Fraunhofer approximations, and Young's fringe spacing
`λz/d`. They include convergence in grid spacing and window size.
