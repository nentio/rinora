//! Young's double-slit experiment simulated with the angular spectrum method.
//!
//! A zero-dependency proof of concept; see `optics/README.md`.

mod analytic;
mod aperture;
mod complex;
mod config;
mod fft;
mod field;
mod metrics;
mod output;
mod propagation;
mod validation;

use config::Config;
use field::Field;
use std::f64::consts::PI;
use std::process::ExitCode;

const USAGE: &str = "\
usage: optics simulate [--name=value ...]   run one simulation, write images
       optics validate                       run the convergence studies
       optics --help";

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let result = match args.next().as_deref() {
        Some("simulate") => Config::from_args(args).and_then(|c| simulate(&c)),
        Some("validate") => {
            validation::run();
            Ok(())
        }
        Some("-h" | "--help") | None => {
            println!("{USAGE}\n\n{}", config::USAGE);
            Ok(())
        }
        Some(other) => Err(format!("unknown command `{other}`\n\n{USAGE}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

/// The whole experiment: source → aperture → propagation → intensity and
/// phase → comparison with theory → images.
fn simulate(c: &Config) -> Result<(), String> {
    let g = c.grid;

    // 1. Light: a monochromatic plane wave at normal incidence.
    let mut field = Field::plane_wave(g, c.amplitude);
    // 2. Aperture: the double slit at z = 0.
    c.slit.apply(&mut field);
    let power_in = field.power();
    // 3. Propagation to the screen.
    let screen = propagation::angular_spectrum(&field, c.wavelength, c.distance, c.band_limit);
    // 4. Observables.
    let intensity = screen.intensity();
    let phase = screen.phase();
    // 5. Theory on the same samples.
    let fresnel = analytic::fresnel_field(&c.slit, c.amplitude, c.wavelength, c.distance, g);

    // 6. Images and profile.
    std::fs::create_dir_all(&c.output_dir).map_err(|e| e.to_string())?;
    // Guard the grey scale against an all-dark screen.
    let i_max = intensity
        .iter()
        .copied()
        .fold(0.0, f64::max)
        .max(f64::MIN_POSITIVE);
    write(
        c,
        "intensity.pgm",
        output::pgm(g.nx, g.ny, &intensity, 0.0, i_max),
    )?;
    write(c, "phase.pgm", output::pgm(g.nx, g.ny, &phase, -PI, PI))?;

    let x: Vec<f64> = (0..g.nx).map(|i| g.x(i)).collect();
    let i0 = c.amplitude * c.amplitude;
    let row =
        |f: &Field| -> Vec<f64> { f.center_row().iter().map(|u| u.norm_sqr() / i0).collect() };
    let (asm_row, fresnel_row) = (row(&screen), row(&fresnel));
    let x_mm: Vec<f64> = x.iter().map(|x| x * 1e3).collect();
    let svg = output::line_plot(
        &format!(
            "Double slit, a = {} µm, d = {} µm, λ = {} nm, z = {} mm",
            c.slit.width * 1e6,
            c.slit.separation * 1e6,
            c.wavelength * 1e9,
            c.distance * 1e3
        ),
        "x (mm) at y = 0",
        "I / I₀",
        &x_mm,
        &[
            output::Series {
                label: "angular spectrum",
                color: "#1f4e9c",
                dashed: false,
                y: &asm_row,
            },
            output::Series {
                label: "Fresnel (analytic)",
                color: "#d1495b",
                dashed: true,
                y: &fresnel_row,
            },
        ],
    );
    write(c, "profile.svg", svg.into_bytes())?;

    // 7. Summary.
    let (a, d, lambda, z) = (c.slit.width, c.slit.separation, c.wavelength, c.distance);
    println!(
        "grid             {} × {} samples, pitch {:.3} µm, window {:.3} mm × {:.3} mm",
        g.nx,
        g.ny,
        g.dx * 1e6,
        g.width() * 1e3,
        g.height() * 1e3
    );
    println!("slit sampling    a/dx = {:.1}", a / g.dx);
    println!(
        "Fresnel number   (d + a)²/(λz) = {:.3}  (Fraunhofer regime needs ≪ 1)",
        (d + a) * (d + a) / (lambda * z)
    );
    if c.band_limit {
        let f_lim = propagation::band_limit_frequency(lambda, z, g.width());
        let f_nyquist = 1.0 / (2.0 * g.dx);
        println!(
            "band limit       f_lim = {:.3e} 1/m ({:.0}% of Nyquist {:.3e} 1/m)",
            f_lim,
            100.0 * (f_lim / f_nyquist).min(1.0),
            f_nyquist
        );
    }
    println!(
        "power            screen / aperture = {:.6}",
        screen.power() / power_in
    );
    let search = metrics::fringe_search_half_width(&c.slit, lambda, z);
    let spacing = metrics::fringe_spacing(&x, &asm_row, &c.slit, lambda, z);
    println!(
        "fringe spacing   λz/d = {:.4} mm, measured {} (dark fringes, |x| ≤ {:.3} mm)",
        lambda * z / d * 1e3,
        spacing.map_or("n/a".into(), |s| format!("{:.4} mm", s * 1e3)),
        search * 1e3
    );
    let roi = metrics::central_half_width(&c.slit, lambda, z);
    let central: Vec<usize> = (0..g.nx).filter(|&i| x[i].abs() <= roi).collect();
    let pick = |v: &[f64]| -> Vec<f64> { central.iter().map(|&i| v[i]).collect() };
    println!(
        "vs Fresnel       relative L2 intensity error {:.3e} at y = 0, |x| ≤ {:.3} mm",
        metrics::relative_l2(&pick(&asm_row), &pick(&fresnel_row)),
        roi * 1e3
    );
    println!(
        "                 relative L2 intensity error {:.3e} over the whole window",
        metrics::relative_l2(&intensity, &fresnel.intensity())
    );
    println!(
        "wrote            {}/{{intensity.pgm, phase.pgm, profile.svg}}",
        c.output_dir.display()
    );
    Ok(())
}

fn write(c: &Config, name: &str, bytes: Vec<u8>) -> Result<(), String> {
    let path = c.output_dir.join(name);
    std::fs::write(&path, bytes).map_err(|e| format!("{}: {e}", path.display()))
}
