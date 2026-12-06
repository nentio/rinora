//! Validation report for the double-slit simulation.
//!
//! Compares the angular spectrum method (ASM) with the reference solutions in
//! `optics::analytic` and prints the results as Markdown tables. Errors are relative
//! L² norms over the screen region holding the first two diffraction lobes of each
//! slit. Run with:
//!
//! ```sh
//! cargo run --release -p rinora --example validation
//! ```

use rinora_lib::optics::analytic::{
    fraunhofer_intensity, fresnel_field, rayleigh_sommerfeld_field,
};
use rinora_lib::optics::params::Params;
use rinora_lib::optics::simulation::{Simulation, run};
use rinora_lib::optics::validation::{compare_field, compare_intensity};

/// Reference solutions are evaluated at no more than about this many points per axis.
const MAX_POINTS: usize = 4000;

fn main() {
    let start = std::time::Instant::now();
    let base = base();
    println!("# Validation report\n");
    println!(
        "Geometry: λ = {} nm, a = {} µm, d = {} µm, A₀ = {}. Errors are relative L² norms \
         over |x| ≤ (d + a)/2 + 2λz/a (and |y| ≤ h/2 + 2λz/h in 2-D).\n",
        base.wavelength * 1e9,
        base.slit_width * 1e6,
        base.slit_separation * 1e6,
        base.amplitude
    );
    resolution(&base);
    window(&base);
    near_to_far(&base);
    two_dimensional();
    println!("_Generated in {:.1} s._", start.elapsed().as_secs_f64());
}

/// He-Ne light on 50 µm slits 250 µm apart, screen at z = 0.1 m (Fresnel number ≈ 1.4).
fn base() -> Params {
    Params {
        wavelength: 632.8e-9,
        amplitude: 1.0,
        slit_width: 50e-6,
        slit_separation: 250e-6,
        distance: 0.1,
        nx: 32768,
        ny: 1,
        dx: 1e-6,
        band_limit: true,
        ..Params::default()
    }
}

/// Simulates, panicking with a readable message on invalid parameters.
fn simulate(p: &Params) -> Simulation {
    run(p).unwrap_or_else(|e| panic!("invalid parameters: {e}"))
}

/// Sample stride that keeps reference evaluations under [`MAX_POINTS`] per axis.
fn stride(p: &Params) -> usize {
    let (half_x, _) = p.pattern_half_width();
    let samples = (2.0 * half_x / p.dx) as usize;
    samples.div_ceil(MAX_POINTS).next_power_of_two()
}

fn exact_errors(sim: &Simulation) -> (f64, f64) {
    let p = sim.params;
    let e = compare_field(sim, stride(&p), |x, _| {
        rayleigh_sommerfeld_field(&p, x).unwrap()
    });
    (e.field, e.intensity)
}

fn order(previous: Option<f64>, current: f64) -> String {
    previous.map_or("–".into(), |prev| {
        format!("{:.2}", (prev / current).log2())
    })
}

/// Refines dx at a fixed window; the reference is exact, so this is pure numerical error.
fn resolution(base: &Params) {
    // Wide enough that the window error (study 2) is far below the discretisation error.
    let window = 131.072e-3;
    println!(
        "## 1. Resolution (1-D, z = {} m, window {:.3} mm, band-limited)\n",
        base.distance,
        window * 1e3
    );
    println!("Reference: Rayleigh–Sommerfeld integral (exact for this aperture field).\n");
    println!("| dx (µm) | a/dx | nx | field error | order | intensity error | order |");
    println!("|---:|---:|---:|---:|---:|---:|---:|");
    let mut previous: Option<(f64, f64)> = None;
    for nx in [16384, 32768, 65536, 131072, 262144, 524288] {
        let dx = window / nx as f64;
        let p = Params { nx, dx, ..*base };
        let (field, intensity) = exact_errors(&simulate(&p));
        println!(
            "| {:.3} | {:.1} | {nx} | {field:.2e} | {} | {intensity:.2e} | {} |",
            dx * 1e6,
            p.slit_width / dx,
            order(previous.map(|e| e.0), field),
            order(previous.map(|e| e.1), intensity),
        );
        previous = Some((field, intensity));
    }
    println!();
}

/// Enlarges the window at fixed dx, with and without the band limit.
fn window(base: &Params) {
    let (half_x, _) = base.pattern_half_width();
    println!(
        "## 2. Window size (1-D, z = {} m, dx = {} µm)\n",
        base.distance,
        base.dx * 1e6
    );
    println!(
        "The pattern region is |x| ≤ {:.2} mm. Without the band limit the ASM is accurate \
         only for z ≤ nx·dx²/λ.\n",
        half_x * 1e3
    );
    println!(
        "| nx | window (mm) | nx·dx²/λ (m) | field error, band-limited | power ratio | field error, no band limit |"
    );
    println!("|---:|---:|---:|---:|---:|---:|");
    for nx in [8192, 16384, 32768, 65536, 131072] {
        let limited = simulate(&Params {
            nx,
            band_limit: true,
            ..*base
        });
        let unlimited = simulate(&Params {
            nx,
            band_limit: false,
            ..*base
        });
        let width = nx as f64 * base.dx;
        println!(
            "| {nx} | {:.1} | {:.3} | {:.2e} | {:.4} | {:.2e} |",
            width * 1e3,
            width * base.dx / base.wavelength,
            exact_errors(&limited).0,
            limited.power_ratio(),
            exact_errors(&unlimited).0,
        );
    }
    println!();
}

/// Moves the screen from the Fresnel to the Fraunhofer regime.
fn near_to_far(base: &Params) {
    let z_far = base.fraunhofer_distance();
    println!(
        "## 3. Near to far field (1-D, dx = {} µm, band-limited)\n",
        base.dx * 1e6
    );
    println!(
        "z_F = (d + a)²/λ = {z_far:.4} m. The window grows with z to hold the pattern. \
         Each column compares the ASM with one reference: against the exact solution it \
         measures numerical error, against the approximations it measures (mostly) the \
         error of the approximation. The last column is the measured dark-fringe spacing \
         relative to λz/d.\n"
    );
    println!(
        "| z/z_F | z (m) | nx | vs exact, field | vs Fresnel, field | vs Fresnel, intensity | vs Fraunhofer, intensity | spacing/(λz/d) − 1 |"
    );
    println!("|---:|---:|---:|---:|---:|---:|---:|---:|");
    for ratio in [0.25, 1.0, 4.0, 16.0, 64.0] {
        let distance = ratio * z_far;
        let probe = Params { distance, ..*base };
        let (half_x, _) = probe.pattern_half_width();
        let nx = ((3.0 * half_x / base.dx) as usize)
            .next_power_of_two()
            .max(base.nx);
        let p = Params { nx, ..probe };
        let sim = simulate(&p);
        let s = stride(&p);
        let exact = compare_field(&sim, s, |x, _| rayleigh_sommerfeld_field(&p, x).unwrap());
        let fresnel = compare_field(&sim, s, |x, y| fresnel_field(&p, x, y).unwrap());
        let fraunhofer = compare_intensity(&sim, s, |x, y| fraunhofer_intensity(&p, x, y));
        let spacing = sim.measured_fringe_spacing().map_or("–".into(), |m| {
            format!("{:+.2e}", m / p.fringe_spacing() - 1.0)
        });
        println!(
            "| {ratio} | {distance:.4} | {nx} | {:.2e} | {:.2e} | {:.2e} | {fraunhofer:.2e} | {spacing} |",
            exact.field, fresnel.field, fresnel.intensity,
        );
    }
    println!();
}

/// Finite slits on a 2-D grid, against the 2-D Fresnel solution. The geometry keeps
/// angles small so that the paraxial error of the reference stays below ~10⁻³.
fn two_dimensional() {
    let base = Params {
        wavelength: 632.8e-9,
        amplitude: 1.0,
        slit_width: 200e-6,
        slit_separation: 600e-6,
        slit_height: 600e-6,
        distance: 0.2,
        band_limit: true,
        ..Params::default()
    };
    let window = 10.24e-3;
    println!(
        "## 4. Two dimensions (a = {} µm, d = {} µm, h = {} µm, z = {} m, window {} mm square)\n",
        base.slit_width * 1e6,
        base.slit_separation * 1e6,
        base.slit_height * 1e6,
        base.distance,
        window * 1e3
    );
    println!("Reference: 2-D Fresnel integral (paraxial).\n");
    println!(
        "| nx × ny | dx = dy (µm) | a/dx | field error | order | intensity error | order | power ratio |"
    );
    println!("|---:|---:|---:|---:|---:|---:|---:|---:|");
    let mut previous: Option<(f64, f64)> = None;
    for n in [256, 512, 1024, 2048] {
        let dx = window / n as f64;
        let p = Params {
            nx: n,
            ny: n,
            dx,
            dy: dx,
            ..base
        };
        let sim = simulate(&p);
        let e = compare_field(&sim, (n / 256).max(1), |x, y| {
            fresnel_field(&p, x, y).unwrap()
        });
        println!(
            "| {n} × {n} | {:.1} | {:.1} | {:.2e} | {} | {:.2e} | {} | {:.4} |",
            dx * 1e6,
            p.slit_width / dx,
            e.field,
            order(previous.map(|e| e.0), e.field),
            e.intensity,
            order(previous.map(|e| e.1), e.intensity),
            sim.power_ratio(),
        );
        previous = Some((e.field, e.intensity));
    }
    println!();
}
