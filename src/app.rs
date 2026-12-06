use crate::api::{self, Profile, SimulationRequest, SimulationResponse};
use crate::plot::{LineChart, Series};
use std::f64::consts::PI;
use leptos::prelude::*;
use leptos::task::spawn_local;

/// Parameters as edited in the form, in display units.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Form {
    wavelength_nm: f64,
    amplitude: f64,
    slit_width_um: f64,
    slit_separation_um: f64,
    slit_height_um: f64,
    distance_m: f64,
    two_d: bool,
    nx: usize,
    ny: usize,
    dx_um: f64,
    dy_um: f64,
    band_limit: bool,
}

impl Form {
    /// Infinitely long slits, screen near the far field.
    fn one_d() -> Self {
        Self {
            wavelength_nm: 632.8,
            amplitude: 1.0,
            slit_width_um: 50.0,
            slit_separation_um: 250.0,
            slit_height_um: 400.0,
            distance_m: 0.5,
            two_d: false,
            nx: 32768,
            ny: 512,
            dx_um: 1.0,
            dy_um: 4.0,
            band_limit: true,
        }
    }

    /// Finite slits on a 2-D grid, screen in the Fresnel regime.
    fn two_d() -> Self {
        Self {
            slit_width_um: 100.0,
            slit_separation_um: 400.0,
            slit_height_um: 400.0,
            distance_m: 0.2,
            two_d: true,
            nx: 2048,
            ny: 512,
            dx_um: 4.0,
            dy_um: 4.0,
            ..Self::one_d()
        }
    }

    fn request(&self) -> SimulationRequest {
        SimulationRequest {
            wavelength: self.wavelength_nm * 1e-9,
            amplitude: self.amplitude,
            slit_width: self.slit_width_um * 1e-6,
            slit_separation: self.slit_separation_um * 1e-6,
            slit_height: self.slit_height_um * 1e-6,
            distance: self.distance_m,
            nx: self.nx,
            ny: if self.two_d { self.ny } else { 1 },
            dx: self.dx_um * 1e-6,
            dy: self.dy_um * 1e-6,
            band_limit: self.band_limit,
        }
    }
}

const NX_OPTIONS: &[usize] = &[
    256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144, 524288, 1048576,
];
const NY_OPTIONS: &[usize] = &[64, 128, 256, 512, 1024, 2048];

#[component]
pub fn App() -> impl IntoView {
    let form = RwSignal::new(Form::one_d());
    let result = RwSignal::new(None::<Result<SimulationResponse, String>>);
    let running = RwSignal::new(false);
    let log_scale = RwSignal::new(false);
    let relative_phase = RwSignal::new(true);

    let run = move || {
        if running.get_untracked() {
            return;
        }
        running.set(true);
        let request = form.get_untracked().request();
        spawn_local(async move {
            result.set(Some(api::simulate(request).await));
            running.set(false);
        });
    };
    run();

    let response = move || result.get().and_then(Result::ok);

    view! {
        <main class="layout">
            <aside class="controls">
                <h1>"Double slit"</h1>
                <p class="subtitle">"Angular spectrum method"</p>
                <div class="presets">
                    <button on:click=move |_| form.set(Form::one_d())>"1-D preset"</button>
                    <button on:click=move |_| form.set(Form::two_d())>"2-D preset"</button>
                </div>

                <h2>"Light"</h2>
                {number_input("Wavelength λ", "nm", form, |f| f.wavelength_nm, |f, v| f.wavelength_nm = v)}
                {number_input("Amplitude A₀", "√(W/m²)", form, |f| f.amplitude, |f, v| f.amplitude = v)}

                <h2>"Slits"</h2>
                {number_input("Width a", "µm", form, |f| f.slit_width_um, |f, v| f.slit_width_um = v)}
                {number_input("Separation d", "µm", form, |f| f.slit_separation_um, |f, v| f.slit_separation_um = v)}
                <Show when=move || form.with(|f| f.two_d)>
                    {number_input("Height h", "µm", form, |f| f.slit_height_um, |f, v| f.slit_height_um = v)}
                </Show>
                {number_input("Distance to screen z", "m", form, |f| f.distance_m, |f, v| f.distance_m = v)}

                <h2>"Grid"</h2>
                <label class="field check">
                    <input
                        type="checkbox"
                        prop:checked=move || form.with(|f| f.two_d)
                        on:change=move |ev| form.update(|f| f.two_d = event_target_checked(&ev))
                    />
                    <span>"2-D (finite slit height)"</span>
                </label>
                {size_select("Samples nx", NX_OPTIONS, form, |f| f.nx, |f, n| f.nx = n)}
                {number_input("Spacing dx", "µm", form, |f| f.dx_um, |f, v| f.dx_um = v)}
                <Show when=move || form.with(|f| f.two_d)>
                    {size_select("Samples ny", NY_OPTIONS, form, |f| f.ny, |f, n| f.ny = n)}
                    {number_input("Spacing dy", "µm", form, |f| f.dy_um, |f, v| f.dy_um = v)}
                </Show>
                <label class="field check">
                    <input
                        type="checkbox"
                        prop:checked=move || form.with(|f| f.band_limit)
                        on:change=move |ev| form.update(|f| f.band_limit = event_target_checked(&ev))
                    />
                    <span>"Band-limit the transfer function"</span>
                </label>
                <p class="hint">
                    {move || form.with(|f| format!(
                        "Window {} × {}",
                        length(f.nx as f64 * f.dx_um * 1e-6),
                        if f.two_d { length(f.ny as f64 * f.dy_um * 1e-6) } else { "∞ (1-D)".into() },
                    ))}
                </p>

                <button class="run" on:click=move |_| run() disabled=move || running.get()>
                    {move || if running.get() { "Running…" } else { "Run simulation" }}
                </button>
                {move || match result.get() {
                    Some(Err(error)) => view! { <p class="error">{error}</p> }.into_any(),
                    _ => ().into_any(),
                }}
            </aside>

            <section class="results">
                <div class="toggles">
                    <label>
                        <input
                            type="checkbox"
                            prop:checked=move || log_scale.get()
                            on:change=move |ev| log_scale.set(event_target_checked(&ev))
                        />
                        " Logarithmic intensity"
                    </label>
                    <label>
                        <input
                            type="checkbox"
                            prop:checked=move || relative_phase.get()
                            on:change=move |ev| relative_phase.set(event_target_checked(&ev))
                        />
                        " Phase relative to a spherical wave from the slits"
                    </label>
                </div>
                {move || response().map(|r| view! {
                    <Profiles profile=r.profile.clone() log_scale relative_phase/>
                    <Summary response=r/>
                })}
            </section>
        </main>
    }
}

/// Intensity and phase along the x axis, with reference solutions.
#[component]
fn Profiles(profile: Profile, log_scale: RwSignal<bool>, relative_phase: RwSignal<bool>) -> impl IntoView {
    let x_mm: Vec<f64> = profile.x.iter().map(|x| x * 1e3).collect();
    let points = move |ys: &[f64]| x_mm.iter().copied().zip(ys.iter().copied()).collect::<Vec<_>>();
    let mut intensity = vec![
        Series { label: "Fraunhofer", class: "fraunhofer", points: points(&profile.fraunhofer) },
        Series { label: "Fresnel", class: "fresnel", points: points(&profile.fresnel) },
        Series { label: "Simulated (ASM)", class: "simulated", points: points(&profile.intensity) },
    ];
    if let Some(exact) = &profile.exact {
        intensity.push(Series {
            label: "Exact (Rayleigh–Sommerfeld)",
            class: "exact",
            points: points(exact),
        });
    }
    let phase = Series { label: "arg U", class: "simulated", points: points(&profile.phase) };
    let relative = Series {
        label: "arg(U·e^{−ikr})",
        class: "simulated",
        points: points(&profile.relative_phase),
    };
    view! {
        <div class="panel">
            <h2>"Intensity on the screen, y = 0"</h2>
            {move || view! {
                <LineChart
                    series=intensity.clone()
                    x_label="x (mm)"
                    y_label="I (W/m²)"
                    log_y=log_scale.get()
                />
            }}
        </div>
        <div class="panel">
            <h2>"Phase on the screen, y = 0"</h2>
            {move || view! {
                <LineChart
                    series=vec![if relative_phase.get() { relative.clone() } else { phase.clone() }]
                    x_label="x (mm)"
                    y_label="phase (rad)"
                    y_range=(-PI, PI)
                />
            }}
        </div>
    }
}

/// Diagnostics and warnings of a run.
#[component]
fn Summary(response: SimulationResponse) -> impl IntoView {
    let d = response.diagnostics;
    let measured = d.measured_fringe_spacing.map_or("–".into(), |m| {
        format!("{} ({:+.2e} relative)", length(m), m / d.fringe_spacing - 1.0)
    });
    let rows = [
        ("Fringe spacing λz/d", length(d.fringe_spacing)),
        ("Measured (dark fringes)", measured),
        ("Fresnel number (d + a)²/λz", format!("{:.3}", d.fresnel_number)),
        ("Far-field distance (d + a)²/λ", length(d.fraunhofer_distance)),
        ("Samples per slit a/dx", format!("{:.1}", d.samples_per_slit)),
        ("Window", if d.window_y > 0.0 {
            format!("{} × {}", length(d.window_x), length(d.window_y))
        } else {
            length(d.window_x)
        }),
        ("Power on screen / through slits", format!("{:.4}", d.power_ratio)),
        ("Computation time", format!("{:.0} ms", d.elapsed_ms)),
    ];
    view! {
        <div class="panel">
            <h2>"Diagnostics"</h2>
            <table class="diagnostics">
                {rows.into_iter().map(|(k, v)| view! { <tr><th>{k}</th><td>{v}</td></tr> }).collect_view()}
            </table>
            <ul class="warnings">
                {response.warnings.into_iter().map(|w| view! { <li>{w}</li> }).collect_view()}
            </ul>
        </div>
    }
}

fn number_input(
    label: &'static str,
    unit: &'static str,
    form: RwSignal<Form>,
    get: fn(&Form) -> f64,
    set: fn(&mut Form, f64),
) -> impl IntoView {
    view! {
        <label class="field">
            <span>{label}</span>
            <input
                type="number"
                step="any"
                prop:value=move || form.with(get).to_string()
                on:change=move |ev| {
                    if let Ok(v) = event_target_value(&ev).parse::<f64>() {
                        form.update(|f| set(f, v));
                    }
                }
            />
            <span class="unit">{unit}</span>
        </label>
    }
}

fn size_select(
    label: &'static str,
    options: &'static [usize],
    form: RwSignal<Form>,
    get: fn(&Form) -> usize,
    set: fn(&mut Form, usize),
) -> impl IntoView {
    view! {
        <label class="field">
            <span>{label}</span>
            <select on:change=move |ev| {
                if let Ok(n) = event_target_value(&ev).parse::<usize>() {
                    form.update(|f| set(f, n));
                }
            }>
                {options
                    .iter()
                    .map(|&n| view! {
                        <option value=n.to_string() selected=move || form.with(get) == n>{n}</option>
                    })
                    .collect_view()}
            </select>
            <span class="unit"></span>
        </label>
    }
}

/// A length with a readable unit.
pub fn length(metres: f64) -> String {
    let a = metres.abs();
    if a >= 1.0 {
        format!("{metres:.3} m")
    } else if a >= 1e-3 {
        format!("{:.3} mm", metres * 1e3)
    } else if a >= 1e-6 {
        format!("{:.2} µm", metres * 1e6)
    } else {
        format!("{:.1} nm", metres * 1e9)
    }
}
