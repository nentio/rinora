//! Physics validation of the double-slit simulation against reference solutions.
//! Smaller versions of the studies in `examples/validation.rs`.

use rinora_lib::optics::analytic::{
    fraunhofer_intensity, fresnel_field, rayleigh_sommerfeld_field,
};
use rinora_lib::optics::params::Params;
use rinora_lib::optics::simulation::run;
use rinora_lib::optics::validation::{compare_field, compare_intensity};

/// He-Ne light on 50 µm slits 250 µm apart, 1-D, screen at Fresnel number ≈ 1.4.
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

/// Field error against the exact (Rayleigh–Sommerfeld) solution.
fn exact_error(p: &Params) -> f64 {
    let sim = run(p).unwrap();
    compare_field(&sim, 4, |x, _| rayleigh_sommerfeld_field(p, x).unwrap()).field
}

#[test]
fn converges_to_the_exact_solution_at_second_order() {
    let window = 32.768e-3;
    let errors: Vec<f64> = [8192, 16384, 32768]
        .iter()
        .map(|&nx| {
            exact_error(&Params {
                nx,
                dx: window / nx as f64,
                ..base()
            })
        })
        .collect();
    for pair in errors.windows(2) {
        let order = (pair[0] / pair[1]).log2();
        assert!(order > 1.6, "order {order:.2}, errors {errors:?}");
    }
    assert!(errors[2] < 1e-3, "{errors:?}");
}

#[test]
fn band_limit_prevents_wrap_around_in_a_small_window() {
    let small = Params { nx: 8192, ..base() };
    let limited = exact_error(&small);
    let unlimited = exact_error(&Params {
        band_limit: false,
        ..small
    });
    assert!(limited < 5e-3, "{limited}");
    assert!(unlimited > 0.1, "{unlimited}");
}

#[test]
fn agrees_with_fresnel_in_the_near_field() {
    let p = Params {
        distance: 0.25 * base().fraunhofer_distance(),
        ..base()
    };
    let sim = run(&p).unwrap();
    let errors = compare_field(&sim, 4, |x, y| fresnel_field(&p, x, y).unwrap());
    assert!(errors.intensity < 1e-3, "{errors:?}");
    // Far from Fraunhofer here: the pattern is still forming.
    let fraunhofer = compare_intensity(&sim, 4, |x, y| fraunhofer_intensity(&p, x, y));
    assert!(fraunhofer > 0.1, "{fraunhofer}");
}

#[test]
fn reaches_fraunhofer_and_young_fringe_spacing_in_the_far_field() {
    let p = Params {
        distance: 16.0 * base().fraunhofer_distance(),
        nx: 262144,
        ..base()
    };
    let sim = run(&p).unwrap();
    assert!(sim.warnings().is_empty(), "{:?}", sim.warnings());
    let fraunhofer = compare_intensity(&sim, 64, |x, y| fraunhofer_intensity(&p, x, y));
    assert!(fraunhofer < 1e-3, "{fraunhofer}");
    let spacing = sim.measured_fringe_spacing().unwrap();
    assert!(
        (spacing / p.fringe_spacing() - 1.0).abs() < 2e-4,
        "{spacing}"
    );
}

#[test]
fn conserves_power_without_band_limit() {
    let p = Params {
        nx: 131072,
        band_limit: false,
        ..base()
    };
    let sim = run(&p).unwrap();
    assert!(
        (sim.power_ratio() - 1.0).abs() < 1e-12,
        "{}",
        sim.power_ratio()
    );
}

#[test]
fn two_dimensional_converges_to_fresnel() {
    let base = Params {
        slit_width: 200e-6,
        slit_separation: 600e-6,
        slit_height: 600e-6,
        distance: 0.2,
        ..base()
    };
    let window = 10.24e-3;
    let errors: Vec<f64> = [512, 1024]
        .iter()
        .map(|&n| {
            let dx = window / n as f64;
            let p = Params {
                nx: n,
                ny: n,
                dx,
                dy: dx,
                ..base
            };
            let sim = run(&p).unwrap();
            compare_field(&sim, n / 256, |x, y| fresnel_field(&p, x, y).unwrap()).intensity
        })
        .collect();
    assert!(errors[0] / errors[1] > 3.0, "{errors:?}");
    assert!(errors[1] < 1e-2, "{errors:?}");
}
