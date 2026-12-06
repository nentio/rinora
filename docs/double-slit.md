# Young's double slit with the angular spectrum method

This document describes the physics model, the numerical method, the reference
solutions used to check it, the validation results, and the limitations of the
proof of concept. The code lives in `src-tauri/src/optics/` and uses only the Rust
standard library; every quantity is an `f64` in SI units.

| Stage | Module | What it does |
|---|---|---|
| Complex arithmetic | `complex.rs` | `Complex` over `f64` |
| Fourier transform | `fft.rs` | radix-2 FFT in 1-D and 2-D, DFT frequencies |
| Light source, field | `field.rs` | sampling grid, complex field, plane wave |
| Aperture | `aperture.rs` | double-slit transmittance |
| Propagation | `propagation.rs` | angular spectrum transfer function, band limit |
| Parameters | `params.rs` | parameter set, validation, derived scales |
| Pipeline | `simulation.rs` | source → slits → screen, diagnostics |
| References | `analytic.rs` | Fraunhofer, Fresnel, Rayleigh–Sommerfeld |
| Error measures | `validation.rs` | relative L² errors over the pattern |

## 1. Physical model

**Field.** Light is a monochromatic scalar wave `U(x, y, z)·e^{−iωt}` in vacuum
(refractive index 1). Its complex amplitude obeys the Helmholtz equation
`(∇² + k²)U = 0` with `k = 2π/λ`. Polarisation is ignored. `U` is in √(W/m²), so
`I = |U|²` is the irradiance in W/m² (the time-averaging factor ½ is absorbed into
the amplitude).

**Source.** A fully coherent plane wave of amplitude `A₀` at normal incidence,
`U_inc = A₀` in the plane of the slits (`z = 0`).

**Aperture.** An opaque screen with two identical rectangular openings of width
`a` along `x`, centred at `x = ±d/2`, and height `h` along `y`. The screen is a
*thin element* (Kirchhoff boundary conditions): just behind it,
`U(x, y, 0⁺) = t(x, y)·U_inc` with `t = 1` in the openings and `0` elsewhere.

Two geometries are supported:

* **1-D** (`ny = 1`): the slits are infinitely long, the field does not depend on
  `y`, and the problem reduces to the `(x, z)` plane. This is the textbook
  double slit and allows large grids and an exact reference solution.
* **2-D** (`ny > 1`): slits of finite height `h` on an `nx × ny` grid.

**Characteristic scales.** Fringe period `Λ = λz/d`; far-field (Fraunhofer)
distance `z_F = (d + a)²/λ`; Fresnel number of the whole aperture
`N_F = (d + a)²/(λz) = z_F/z`. The screen is in the far field when `N_F ≪ 1`.

## 2. Angular spectrum method

Any solution of the Helmholtz equation in `z > 0` that is determined by its values
at `z = 0` can be written as a superposition of plane waves:

```
A(fx, fy)   = ∬ U(x, y, 0) e^{−i2π(fx·x + fy·y)} dx dy
U(x, y, z)  = ∬ A(fx, fy) H(fx, fy; z) e^{+i2π(fx·x + fy·y)} dfx dfy
H(fx, fy; z) = exp(i2πz·√(1/λ² − fx² − fy²))
```

For `fx² + fy² > 1/λ²` the square root is imaginary and `H = exp(−2πz·√(fx² + fy² − 1/λ²))`:
evanescent waves decay. No paraxial approximation is made, and for the same
aperture field the result equals the first Rayleigh–Sommerfeld integral.

**Discretisation.** The field is sampled on `nx × ny` points with spacing
`dx`, `dy`, centred on the axis (`x_j = (j − nx/2)·dx`). The continuous transforms
become DFTs computed with the FFT, at frequencies `f_k = k/(nx·dx)`. Because the DFT
is periodic, the computational window `L = nx·dx` behaves like a torus: light that
leaves one side re-enters on the other. The opaque part of the screen inside the
window acts as zero padding.

**Phase accuracy.** The transfer function is evaluated as
`H = e^{ikz} · exp(−i2πz·f²/(√(1/λ² − f²) + 1/λ))`. This is algebraically the same as
the textbook form but avoids the cancellation in `√(1/λ² − f²) − 1/λ` at small `f`,
where `kz` reaches 10⁶–10⁸ rad.

**Band limit.** The phase of `H` oscillates faster and faster in frequency as `z`
grows. On a frequency grid of pitch `1/L` it is sampled at the Nyquist rate only for

```
|f| ≤ f_limit = 1 / (λ·√((2z/L)² + 1)),
```

which is exactly the condition that a plane wave at angle `θ` travels sideways
less than half the window, `z·tan θ ≤ L/2` (Matsushima & Shimobaba, *Opt. Express*
17, 19662 (2009)). In 2-D the two axes are coupled: a component is kept only if it
propagates and `z·|fx|/w ≤ Lx/2` and `z·|fy|/w ≤ Ly/2`, with
`w = √(1/λ² − fx² − fy²)`. This is stricter than applying `f_limit` to each axis
separately, which would keep oblique components that wrap around. With the band
limit on (the default), components outside this region are discarded: that light would have left the window, and keeping it
would make it wrap around. Without the band limit the method is accurate only for
`z ≲ nx·dx²/λ`.

**Aperture sampling.** Each sample gets the open fraction of its cell, so a slit
edge between samples is represented by a partial value instead of being snapped to
the grid. This makes the sampled aperture spectrum accurate to second order in `dx`,
and the validation below shows second-order convergence.

**Sampling guidelines** (also reported as warnings in the UI):

* `dx ≤ a/4` (and `dy ≤ h/4`): the error falls as `(dx/a)²`.
* The window should hold the first two diffraction lobes of each slit:
  `L/2 ≥ (d + a)/2 + 2λz/a`.
* Far-field fringes should span at least 4 samples: `λz/d ≥ 4·dx`.
* Without the band limit: `z ≤ nx·dx²/λ` (and `z ≤ ny·dy²/λ` in 2-D).
* The slits must lie inside the sampled cells: `d + a ≤ (nx − 1)·dx` and
  `h ≤ (ny − 1)·dy`. This one is enforced; the parameters are rejected otherwise.

## 3. Reference solutions

All references describe the same thin-element aperture and are evaluated
independently of the FFT.

**Fraunhofer (far field, paraxial).**

```
I(x, y) = A₀²·(2a)²/(λz)·sinc²(ax/λz)·cos²(πdx/λz)   ×  h²/(λz)·sinc²(hy/λz)  (2-D only)
```

with `sinc u = sin(πu)/(πu)`. Its dark fringes, the zeros of `cos²`, lie exactly at
`x = (m + ½)·λz/d`.

**Fresnel (paraxial, any distance).**

```
U(x, y) = A₀·e^{ikz}/(iλz) ∬_slits exp(iπ((x − x′)² + (y − y′)²)/(λz)) dx′ dy′
```

For rectangular openings this factorises into 1-D integrals. In 1-D the `y`
integral spans the whole line and contributes exactly `√(iλz)`.

**Rayleigh–Sommerfeld (exact, 1-D).** For fields independent of `y`, the 2-D
Green's function is `G = (i/4)·H₀⁽¹⁾(kr)`, and the first Rayleigh–Sommerfeld integral
becomes

```
U(x, z) = A₀·(ikz/2) ∫_slits H₁⁽¹⁾(kr)/r dx′,   r = √((x − x′)² + z²).
```

This solves the Helmholtz equation exactly for the given aperture field, so the
difference between it and the ASM is purely numerical error. The Hankel function is
evaluated from its large-argument expansion (Abramowitz & Stegun 9.2.7), which is
accurate to machine precision for `kr ≥ 100`, i.e. `z ≳ 10 µm` for visible light.
It is tested against a Bessel integral and the Wronskian `J₁Y₀ − J₀Y₁ = 2/(πx)`.

**Quadrature.** Both integrals have smooth, oscillatory integrands over the open
slits. They are evaluated by composite 16-point Gauss–Legendre quadrature with at
most one radian of phase change per panel (accurate to about 10⁻¹⁴; tested against
series values of the Fresnel integrals `C(1)` and `S(1)`). An integral that would need more
than 1024 panels is not evaluated. This happens when the Fresnel kernel oscillates
too fast, for example when `z` is tiny compared with the window. The reference is
then left out of the profile plot, with a warning, instead of hanging the app or
showing an inaccurate curve.

**Fringe spacing.** `Simulation::measured_fringe_spacing` measures the mean
distance between adjacent dark fringes on the simulated profile within
`|x| < λz/(2a)`. Dark fringes are used because, unlike the bright maxima, they are
not pulled toward the axis by the single-slit envelope. A sample counts as a fringe
if it is the minimum within ±Λ/2, so fine ripples are ignored. Its position is then
refined with a least-squares cubic over ±Λ/8; a parabola would be biased by the
envelope's slope, by about 10⁻³ of Λ.

## 4. Validation

`cargo test -p rinora` runs the unit tests and the physics checks in
`src-tauri/tests/validation.rs`. The full study below is produced by

```sh
cargo run --release -p rinora --example validation
```

in about two seconds. Errors are relative L² norms (`‖u − u_ref‖/‖u_ref‖`) over the
region holding the first two diffraction lobes, `|x| ≤ (d + a)/2 + 2λz/a` (and
`|y| ≤ h/2 + 2λz/h` in 2-D). "Field" errors compare complex amplitudes (amplitude and
phase); "intensity" errors compare `|U|²`. Unless noted: λ = 632.8 nm, a = 50 µm,
d = 250 µm, A₀ = 1.

### 4.1 Resolution: convergence to the exact solution

1-D, z = 0.1 m (N_F ≈ 1.4, Fresnel regime), window 131 mm, band-limited.
Reference: Rayleigh–Sommerfeld.

| dx (µm) | a/dx | nx | field error | order | intensity error | order |
|---:|---:|---:|---:|---:|---:|---:|
| 8.000 | 6.3 | 16384 | 3.39e-2 | – | 6.27e-3 | – |
| 4.000 | 12.5 | 32768 | 1.06e-2 | 1.68 | 2.43e-3 | 1.37 |
| 2.000 | 25.0 | 65536 | 2.82e-3 | 1.91 | 1.54e-3 | 0.66 |
| 1.000 | 50.0 | 131072 | 7.05e-4 | 2.00 | 3.86e-4 | 2.00 |
| 0.500 | 100.0 | 262144 | 1.76e-4 | 2.00 | 9.66e-5 | 2.00 |
| 0.250 | 200.0 | 524288 | 4.41e-5 | 2.00 | 2.42e-5 | 1.99 |

The ASM converges to the exact solution at second order in `dx`, as expected from
the area-weighted aperture. The field error reaches 4·10⁻⁵ at 200 samples per slit.
The intensity order is irregular at coarse resolution (before the asymptotic
regime), then settles at 2.

### 4.2 Window size and the band limit

1-D, z = 0.1 m, dx = 1 µm; the pattern spans |x| ≤ 2.68 mm.

| nx | window (mm) | nx·dx²/λ (m) | field error, band-limited | power ratio | field error, no band limit |
|---:|---:|---:|---:|---:|---:|
| 8192 | 8.2 | 0.013 | 4.75e-3 | 0.9764 | 1.18e-1 |
| 16384 | 16.4 | 0.026 | 1.31e-3 | 0.9925 | 4.04e-2 |
| 32768 | 32.8 | 0.052 | 7.30e-4 | 0.9988 | 2.48e-3 |
| 65536 | 65.5 | 0.104 | 7.05e-4 | 1.0000 | 7.05e-4 |
| 131072 | 131.1 | 0.207 | 7.05e-4 | 1.0000 | 7.05e-4 |

Without the band limit, a window too small for `z ≤ nx·dx²/λ` gives errors of up to
12% from wrapped-around light. With it, the error stays within a factor of 7 of the
discretisation floor (7·10⁻⁴ at this dx), even when only 1.5× the pattern fits in
the window. The power ratio shows how much light left the window. Once the window
is large enough, both variants agree.

### 4.3 Near field to far field

1-D, dx = 1 µm, band-limited, z_F = 0.1422 m; the window grows with z. Each column
compares the ASM with one reference.

| z/z_F | z (m) | nx | vs exact, field | vs Fresnel, field | vs Fresnel, intensity | vs Fraunhofer, intensity | spacing/(λz/d) − 1 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.0356 | 32768 | 9.18e-4 | 3.54e-3 | 5.19e-4 | 2.55e-1 | +8.91e-5 |
| 1 | 0.1422 | 32768 | 6.97e-4 | 5.72e-3 | 4.68e-4 | 1.78e-2 | +5.59e-5 |
| 4 | 0.5689 | 65536 | 1.12e-3 | 2.21e-2 | 7.32e-4 | 1.41e-3 | +6.35e-5 |
| 16 | 2.2756 | 262144 | 8.04e-4 | 8.72e-2 | 5.45e-4 | 5.62e-4 | +3.48e-5 |
| 64 | 9.1024 | 1048576 | 7.28e-4 | 2.89e-1 | 4.98e-4 | 4.99e-4 | +5.42e-5 |

* **Numerical error** (vs exact) stays at 7–11·10⁻⁴ at every distance, the
  discretisation level for dx = 1 µm.
* **Fraunhofer** is off by 25% in the near field. Its error falls about 13-fold
  per 4-fold increase in `z`, until it meets the ASM's own error floor beyond
  `z ≈ 16 z_F`.
* **Fresnel** reproduces the intensity at every distance, but its *field* error
  grows with `z`. The pattern widens as `z` grows, so the neglected paraxial phase
  `k·ρ⁴/(8z³)` (with `ρ ∝ z`) grows too. That phase varies slowly across the
  pattern and barely affects `|U|²`.
* **Fringe spacing.** The measured dark-fringe spacing matches Young's `λz/d` to
  better than 10⁻⁴ at every distance.

### 4.4 Two dimensions

Rectangular slits a = 200 µm, d = 600 µm, h = 600 µm; z = 0.2 m; 10.24 mm square
window; band-limited. Reference: 2-D Fresnel integral. The geometry keeps angles
small, so that the paraxial error of the reference stays well below the errors
shown.

| nx × ny | dx = dy (µm) | a/dx | field error | order | intensity error | order | power ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 × 256 | 40.0 | 5.0 | 1.13e-1 | – | 7.03e-2 | – | 1.0000 |
| 512 × 512 | 20.0 | 10.0 | 2.77e-2 | 2.04 | 2.06e-2 | 1.77 | 1.0000 |
| 1024 × 1024 | 10.0 | 20.0 | 6.77e-3 | 2.03 | 5.23e-3 | 1.98 | 0.9998 |
| 2048 × 2048 | 5.0 | 40.0 | 1.87e-3 | 1.86 | 1.56e-3 | 1.75 | 0.9954 |

The 2-D propagation converges at second order, as in 1-D. The order drops slightly
at the finest grid, likely where the reference's remaining paraxial error and the
band-limit loss (power ratio 0.995) begin to matter. No exact 3-D
reference is implemented, so 2-D is validated only against Fresnel.

### 4.5 Other checks (unit tests)

* The FFT matches a direct DFT; inverse round trip to 10⁻¹⁴; Parseval.
* A plane wave gains exactly the phase `kz`. A tilted plane wave
  (sin θ ≈ 0.39) follows the exact, non-paraxial dispersion relation. Evanescent
  waves decay at the predicted rate.
* Without the band limit, propagation conserves power to 10⁻¹² and composes:
  `z₁` then `z₂` equals `z₁ + z₂`.
* The open area of the sampled aperture equals `2ah` exactly, even for edges
  between samples.
* The 2-D band limit keeps only components whose sideways travel stays within
  half the window on both axes.

## 5. Limitations

* **Scalar thin-element model.** No polarisation, finite screen thickness, or edge
  fields. This is appropriate for `a ≫ λ` (here `a/λ ≈ 80`) and unreliable for
  slits a few wavelengths wide.
* **Ideal source.** Perfectly monochromatic, spatially coherent plane wave at
  normal incidence. Real lasers have finite bandwidth and Gaussian beams; spatially
  partially coherent illumination would reduce fringe visibility. None is modelled.
* **Periodic window.** The DFT makes the window periodic. Light beyond the band
  limit is discarded (the power ratio reports how much), and the outermost
  `(d + a)/2` of the window can still receive wrapped light. Results are reliable
  only inside the diffraction-pattern region recommended above.
* **Grid sizes.** Radix-2 FFT, so `nx` and `ny` must be powers of two.
  `nx·ny ≤ 2²²` (about 64 MB per field) bounds memory. The far field of narrow slits
  needs large windows, which is practical in 1-D but not in 2-D.
* **Exact reference only in 1-D.** The Rayleigh–Sommerfeld reference covers
  infinitely long slits and needs `kz ≥ 100`. The 2-D check relies on the paraxial
  Fresnel integral.
* **Single screen distance.** Each run computes one screen plane. Intensity versus
  `z` would need one inverse FFT per plane and is not implemented.
* **Performance is secondary.** Twiddle factors are recomputed per stage, and the
  2-D FFT copies columns. In the debug build used by `cargo tauri dev`, a
  2048 × 512 run takes noticeably longer than in release.
* **Display data.** The UI receives maps reduced to at most 512 × 256 (intensity
  averaged in blocks, phase taken at block centres) and profiles of at most 2048
  points over 1.5× the diffraction-pattern half-width, so a large window does not
  thin out the plotted fringes. Raw phase `arg U` varies faster than the display can show in the far
  field, which is why the UI defaults to the phase relative to a spherical wave
  from the slits.
