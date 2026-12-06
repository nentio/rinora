//! Schematic of the experimental setup, labelled with the current parameters.

use crate::api::SimulationRequest;
use crate::app::length;
use leptos::prelude::*;

/// Laser, plane wavefronts, double slit, diffracted wavefronts and screen (not to scale).
#[component]
pub fn Setup(request: Signal<SimulationRequest>) -> impl IntoView {
    view! {
        <div class="panel">
            <h2>"Setup (not to scale)"</h2>
            {move || diagram(request.get())}
        </div>
    }
}

fn diagram(r: SimulationRequest) -> impl IntoView {
    const MID: f64 = 100.0;
    const PLATE: f64 = 230.0;
    const SCREEN: f64 = 500.0;
    // Slit centres 60 px apart; widths keep the a : d ratio, but stay visible.
    let half_gap = 30.0;
    let width = (60.0 * r.slit_width / r.slit_separation).clamp(3.0, 40.0);
    let slits = [MID - half_gap, MID + half_gap];

    let wavefronts = (0..6)
        .map(|i| {
            let x = 120.0 + 18.0 * i as f64;
            view! { <line class="wave" x1=x x2=x y1=MID - 55.0 y2=MID + 55.0/> }
        })
        .collect_view();
    let arcs = slits
        .iter()
        .flat_map(|&c| {
            (1..=3).map(move |i| {
                let radius = 30.0 * i as f64;
                view! {
                    <path
                        class="wave"
                        d=format!("M {} {} A {radius} {radius} 0 0 1 {} {}", PLATE + radius * 0.5, c - radius * 0.87, PLATE + radius * 0.5, c + radius * 0.87)
                    />
                }
            })
        })
        .collect_view();
    // Opaque parts of the plate: above, between and below the slits.
    let edges = [
        (20.0, slits[0] - width / 2.0),
        (slits[0] + width / 2.0, slits[1] - width / 2.0),
        (slits[1] + width / 2.0, 180.0),
    ];
    let plate = edges
        .iter()
        .map(
            |&(y0, y1)| view! { <rect class="plate" x=PLATE - 4.0 y=y0 width="8" height=y1 - y0/> },
        )
        .collect_view();
    // Screen with schematic fringes.
    let fringes = (-4..=4)
        .map(|m: i32| {
            let y = MID + 14.0 * m as f64;
            let opacity = 1.0 / (1.0 + 0.25 * (m * m) as f64);
            view! { <rect class="fringe" x=SCREEN - 3.0 y=y - 3.5 width="6" height="7" opacity=opacity/> }
        })
        .collect_view();
    let lambda_nm = r.wavelength * 1e9;
    let fringe = r.wavelength * r.distance / r.slit_separation;
    let height = if r.ny > 1 {
        format!("h = {}", length(r.slit_height))
    } else {
        "infinitely long (1-D)".into()
    };

    view! {
        <svg class="setup" viewBox="0 0 640 210">
            <rect class="laser" x="20" y=MID - 18.0 width="80" height="36" rx="4"/>
            <text class="label" x="60" y=MID + 4.0 text-anchor="middle">"laser"</text>
            <text class="label" x="60" y=MID + 36.0 text-anchor="middle">{format!("λ = {lambda_nm:.1} nm")}</text>
            {wavefronts}
            {plate}
            {arcs}
            <line class="screen" x1=SCREEN x2=SCREEN y1="25" y2="175"/>
            {fringes}

            <line class="dim" x1=PLATE + 40.0 x2=PLATE + 40.0 y1=slits[0] y2=slits[1]/>
            <text class="label" x=PLATE - 10.0 y="14" text-anchor="end">{format!("a = {}", length(r.slit_width))}</text>
            <text class="label" x=PLATE + 46.0 y=MID + 4.0>{format!("d = {}", length(r.slit_separation))}</text>
            <text class="label" x=PLATE + 10.0 y="14">{height}</text>
            <line class="dim" x1=PLATE x2=SCREEN y1="188" y2="188"/>
            <text class="label" x=(PLATE + SCREEN) / 2.0 y="203" text-anchor="middle">{format!("z = {}", length(r.distance))}</text>
            <text class="label" x=SCREEN + 10.0 y="40">"screen"</text>
            <text class="label" x=SCREEN + 10.0 y=MID + 4.0>{format!("λz/d = {}", length(fringe))}</text>
        </svg>
    }
}
