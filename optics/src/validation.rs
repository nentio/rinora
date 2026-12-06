//! Validation studies (`optics validate`): the ASM against the exact
//! Rayleigh–Sommerfeld solution and the Fresnel and Fraunhofer predictions.
//!
//! All studies use the default slit geometry. Studies 1–3 use infinitely
//! long slits (`ny = 1`), for which the exact solution is available; study 4
//! exercises the full 2-D path with finite slits against the Fresnel field.
//! Results are printed as Markdown tables.

use crate::analytic;
use crate::aperture::DoubleSlit;
use crate::complex::Complex;
use crate::config::Config;
use crate::field::{Field, Grid};
use crate::metrics::{self, relative_l2, relative_l2_complex};
use crate::propagation::angular_spectrum;

pub fn run() {
    let c = Config::default();
    let slit = DoubleSlit {
        height: f64::INFINITY,
        ..c.slit
    };
    let (lambda, z) = (c.wavelength, c.distance);
    println!(
        "Geometry: a = {} µm, d = {} µm, λ = {} nm, A₀ = 1.\n",
        slit.width * 1e6,
        slit.separation * 1e6,
        lambda * 1e9
    );
    resolution_study(&slit, lambda, z);
    window_study(&slit, lambda, z);
    regime_study(&slit, lambda);
    study_2d(&c);
}

/// The double slit propagated over `z` on an `nx × 1` grid of pitch `dx`.
fn propagate_line(
    slit: &DoubleSlit,
    lambda: f64,
    z: f64,
    nx: usize,
    dx: f64,
    band_limit: bool,
) -> (Field, f64) {
    let mut field = Field::plane_wave(Grid { nx, ny: 1, dx }, 1.0);
    slit.apply(&mut field);
    let power_in = field.power();
    let out = angular_spectrum(&field, lambda, z, band_limit);
    let power_ratio = out.power() / power_in;
    (out, power_ratio)
}

/// Indices of the samples with `|x| ≤ half_width`.
fn central(grid: Grid, half_width: f64) -> Vec<usize> {
    (0..grid.nx)
        .filter(|&i| grid.x(i).abs() <= half_width)
        .collect()
}

/// Relative L2 errors (field, intensity) of a line field against the exact
/// Rayleigh–Sommerfeld solution over `|x| ≤ half_width`.
fn errors_vs_rayleigh_sommerfeld(
    out: &Field,
    slit: &DoubleSlit,
    lambda: f64,
    z: f64,
    half_width: f64,
) -> (f64, f64) {
    let idx = central(out.grid, half_width);
    let asm: Vec<Complex> = idx.iter().map(|&i| out.data[i]).collect();
    let exact: Vec<Complex> = idx
        .iter()
        .map(|&i| analytic::rayleigh_sommerfeld_field(slit, 1.0, lambda, out.grid.x(i), z))
        .collect();
    (
        relative_l2_complex(&asm, &exact),
        relative_l2(&intensities(&asm), &intensities(&exact)),
    )
}

fn intensities(u: &[Complex]) -> Vec<f64> {
    u.iter().map(|u| u.norm_sqr()).collect()
}

/// Observed convergence order between successive errors when `dx` halves.
fn order(previous: Option<f64>, current: f64) -> String {
    previous.map_or("–".into(), |p| format!("{:.2}", (p / current).log2()))
}

/// Study 1: halve `dx` at a fixed, generous window.
fn resolution_study(slit: &DoubleSlit, lambda: f64, z: f64) {
    let window = 131.072e-3;
    let roi = metrics::central_half_width(slit, lambda, z);
    println!(
        "### 1. Resolution (z = {z} m, L = {} mm, |x| ≤ {:.3} mm)\n",
        window * 1e3,
        roi * 1e3
    );
    println!("| dx (µm) | a/dx | field error | order | intensity error | order |");
    println!("|---:|---:|---:|---:|---:|---:|");
    let mut previous: Option<(f64, f64)> = None;
    for nx in [
        1 << 14,
        1 << 15,
        1 << 16,
        1 << 17,
        1 << 18,
        1 << 19,
        1 << 20,
    ] {
        let dx = window / nx as f64;
        let (out, _) = propagate_line(slit, lambda, z, nx, dx, true);
        let (ef, ei) = errors_vs_rayleigh_sommerfeld(&out, slit, lambda, z, roi);
        println!(
            "| {:.3} | {:.1} | {ef:.2e} | {} | {ei:.2e} | {} |",
            dx * 1e6,
            slit.width / dx,
            order(previous.map(|p| p.0), ef),
            order(previous.map(|p| p.1), ei)
        );
        previous = Some((ef, ei));
    }
    println!();
}

/// Study 2: grow the window at fixed `dx`, with and without the band limit.
fn window_study(slit: &DoubleSlit, lambda: f64, z: f64) {
    let dx = 1e-6;
    let roi = metrics::central_half_width(slit, lambda, z);
    println!(
        "### 2. Window (z = {z} m, dx = {} µm, |x| ≤ {:.3} mm)\n",
        dx * 1e6,
        roi * 1e3
    );
    println!(
        "| L (mm) | L/(2z·λ/a) | intensity error, band-limited | power kept | intensity error, no band limit |"
    );
    println!("|---:|---:|---:|---:|---:|");
    for nx in [1 << 13, 1 << 14, 1 << 15, 1 << 16, 1 << 17] {
        let window = nx as f64 * dx;
        let (out, kept) = propagate_line(slit, lambda, z, nx, dx, true);
        let (_, ei) = errors_vs_rayleigh_sommerfeld(&out, slit, lambda, z, roi);
        let (raw, _) = propagate_line(slit, lambda, z, nx, dx, false);
        let (_, ei_raw) = errors_vs_rayleigh_sommerfeld(&raw, slit, lambda, z, roi);
        println!(
            "| {:.1} | {:.1} | {ei:.2e} | {kept:.6} | {ei_raw:.2e} |",
            window * 1e3,
            window / (2.0 * z * lambda / slit.width),
        );
    }
    println!();
}

/// Study 3: from the near field to the far field. `z` is given in units of
/// the Fraunhofer distance `(d + a)²/λ`.
fn regime_study(slit: &DoubleSlit, lambda: f64) {
    let dx = 1e-6;
    let extent = slit.separation + slit.width;
    let z_fraunhofer = extent * extent / lambda;
    println!(
        "### 3. Near to far field (dx = {} µm, (d + a)²/λ = {:.4} m, |x| ≤ (d + a)/2 + 2λz/a)\n",
        dx * 1e6,
        z_fraunhofer
    );
    println!(
        "| zλ/(d+a)² | z (m) | L (mm) | L/(2z·λ/a) | ASM vs exact | ASM vs Fresnel | ASM vs Fraunhofer | Fresnel vs exact, field / intensity | measured / (λz/d) − 1 |"
    );
    println!("|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for m in [0.25, 1.0, 4.0, 16.0, 64.0] {
        let z = m * z_fraunhofer;
        // At least 16λz/a (8 envelope widths) and 131 072 samples, rounded up
        // to a power of two; the actual window is printed.
        let nx = (16.0 * lambda * z / (slit.width * dx)).max(131_072.0) as usize;
        let nx = nx.next_power_of_two();
        let (out, _) = propagate_line(slit, lambda, z, nx, dx, true);
        let window = out.grid.width();

        let idx = central(out.grid, metrics::central_half_width(slit, lambda, z));
        let asm: Vec<Complex> = idx.iter().map(|&i| out.data[i]).collect();
        let exact: Vec<Complex> = idx
            .iter()
            .map(|&i| analytic::rayleigh_sommerfeld_field(slit, 1.0, lambda, out.grid.x(i), z))
            .collect();
        let fresnel_line = analytic::fresnel_field(slit, 1.0, lambda, z, out.grid);
        let fresnel: Vec<Complex> = idx.iter().map(|&i| fresnel_line.data[i]).collect();
        let fraunhofer: Vec<f64> = idx
            .iter()
            .map(|&i| analytic::fraunhofer_intensity(slit, 1.0, lambda, out.grid.x(i), z))
            .collect();
        let (i_asm, i_exact, i_fresnel) = (
            intensities(&asm),
            intensities(&exact),
            intensities(&fresnel),
        );

        let x: Vec<f64> = (0..nx).map(|i| out.grid.x(i)).collect();
        let predicted = lambda * z / slit.separation;
        let spacing = metrics::fringe_spacing(&x, &out.intensity(), slit, lambda, z);
        println!(
            "| {m} | {z:.4} | {:.0} | {:.1} | {:.2e} | {:.2e} | {:.2e} | {:.2e} / {:.2e} | {} |",
            window * 1e3,
            window / (2.0 * z * lambda / slit.width),
            relative_l2(&i_asm, &i_exact),
            relative_l2(&i_asm, &i_fresnel),
            relative_l2(&i_asm, &fraunhofer),
            relative_l2_complex(&fresnel, &exact),
            relative_l2(&i_fresnel, &i_exact),
            spacing.map_or("n/a".into(), |s| format!("{:+.2e}", s / predicted - 1.0))
        );
    }
    println!();
}

/// Study 4: the 2-D path (finite slits) against the separable Fresnel field.
fn study_2d(c: &Config) {
    let (lambda, z, slit) = (c.wavelength, c.distance, c.slit);
    let window = c.grid.width();
    let roi_x = metrics::central_half_width(&slit, lambda, z);
    let roi_y = slit.height / 2.0 + 2.0 * lambda * z / slit.height;
    println!(
        "### 4. Two dimensions (h = {} µm, z = {z} m, L = {} mm, |x| ≤ {:.3} mm, |y| ≤ {:.3} mm)\n",
        slit.height * 1e6,
        window * 1e3,
        roi_x * 1e3,
        roi_y * 1e3
    );
    println!("| n × n | dx (µm) | intensity error vs Fresnel | order | power kept |");
    println!("|---:|---:|---:|---:|---:|");
    let mut previous = None;
    for n in [256, 512, 1024, 2048] {
        let grid = Grid {
            nx: n,
            ny: n,
            dx: window / n as f64,
        };
        let mut field = Field::plane_wave(grid, 1.0);
        slit.apply(&mut field);
        let out = angular_spectrum(&field, lambda, z, true);
        let fresnel = analytic::fresnel_field(&slit, 1.0, lambda, z, grid);
        let inside: Vec<usize> = (0..grid.len())
            .filter(|k| grid.x(k % n).abs() <= roi_x && grid.y(k / n).abs() <= roi_y)
            .collect();
        let asm: Vec<f64> = inside.iter().map(|&k| out.data[k].norm_sqr()).collect();
        let reference: Vec<f64> = inside.iter().map(|&k| fresnel.data[k].norm_sqr()).collect();
        let error = relative_l2(&asm, &reference);
        println!(
            "| {n} × {n} | {:.1} | {error:.2e} | {} | {:.6} |",
            grid.dx * 1e6,
            order(previous, error),
            out.power() / field.power()
        );
        previous = Some(error);
    }
    println!();
}

#[cfg(test)]
mod tests {
    use super::*;

    const SLIT: DoubleSlit = DoubleSlit {
        width: 50e-6,
        separation: 250e-6,
        height: f64::INFINITY,
    };
    const LAMBDA: f64 = 632.8e-9;

    #[test]
    fn asm_converges_to_the_exact_solution_at_second_order() {
        let z = 0.1;
        let roi = metrics::central_half_width(&SLIT, LAMBDA, z);
        let errors: Vec<f64> = [2e-6, 1e-6, 0.5e-6]
            .iter()
            .map(|&dx| {
                let nx = (131.072e-3 / dx) as usize;
                let (out, _) = propagate_line(&SLIT, LAMBDA, z, nx, dx, true);
                errors_vs_rayleigh_sommerfeld(&out, &SLIT, LAMBDA, z, roi).0
            })
            .collect();
        assert!(errors[1] < 1e-3, "{errors:?}");
        for pair in errors.windows(2) {
            assert!((pair[0] / pair[1]).log2() > 1.8, "{errors:?}");
        }
    }

    #[test]
    fn far_field_matches_fraunhofer_and_fringe_spacing() {
        let z = 64.0 * (300e-6f64).powi(2) / LAMBDA;
        let (dx, nx) = (2e-6, 1 << 20);
        let (out, _) = propagate_line(&SLIT, LAMBDA, z, nx, dx, true);
        let idx = central(out.grid, metrics::central_half_width(&SLIT, LAMBDA, z));
        let asm: Vec<f64> = idx.iter().map(|&i| out.data[i].norm_sqr()).collect();
        let fraunhofer: Vec<f64> = idx
            .iter()
            .map(|&i| analytic::fraunhofer_intensity(&SLIT, 1.0, LAMBDA, out.grid.x(i), z))
            .collect();
        assert!(relative_l2(&asm, &fraunhofer) < 1e-2);

        let x: Vec<f64> = (0..nx).map(|i| out.grid.x(i)).collect();
        let predicted = LAMBDA * z / SLIT.separation;
        let spacing = metrics::fringe_spacing(&x, &out.intensity(), &SLIT, LAMBDA, z).unwrap();
        assert!(
            (spacing / predicted - 1.0).abs() < 1e-3,
            "{spacing} vs {predicted}"
        );
    }

    #[test]
    fn uniform_2d_slits_reduce_to_the_line_model() {
        // Slits spanning the whole window in y are uniform in y, so every row
        // of the 2-D result must equal the ny = 1 result.
        let (nx, dx, z) = (512, 2e-6, 0.01);
        let (line, _) = propagate_line(&SLIT, LAMBDA, z, nx, dx, true);
        let mut field = Field::plane_wave(Grid { nx, ny: 8, dx }, 1.0);
        SLIT.apply(&mut field);
        let plane = angular_spectrum(&field, LAMBDA, z, true);
        for row in plane.data.chunks_exact(nx) {
            assert!(relative_l2_complex(row, &line.data) < 1e-12);
        }
    }
}
