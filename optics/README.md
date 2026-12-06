# optics: Young's double slit with the angular spectrum method

A proof of concept that simulates Young's double-slit experiment end to end,
in Rust, with **no external dependencies**. Complex arithmetic, the FFT,
special functions and the image writers are all implemented here. The goal is
to understand the whole pipeline before deciding how to separate the
scientific model from the software engineering.

```text
plane wave ─► double slit ─► angular spectrum ─► |U|², arg U ─► PGM / SVG
 (source)     (aperture)      (propagation)      (observables)   (output)
                                    │
                    validated against Rayleigh–Sommerfeld,
                    Fresnel and Fraunhofer solutions
```

## Build and run

The crate is compiled with plain `rustc`, so there is no Cargo manifest and no
way to pull in a crate by accident. Binaries go to `../target/optics/`.

```sh
cd optics
make test       # unit tests (43)
make lint       # clippy -D warnings and rustfmt --check
make run        # default simulation, images written to ./out
make validate   # convergence studies, printed as Markdown tables (~3 s)

# any parameter can be overridden (SI units):
make run ARGS="--distance=0.2 --slit-separation=300e-6 --output=out/z20cm"
# infinitely long slits, 1-D cross-section of the same physics:
make run ARGS="--ny=1 --slit-height=inf --nx=131072 --dx=1e-6"
```

`../target/optics/optics --help` lists every parameter:

| parameter | default | meaning |
|---|---|---|
| `--wavelength` | `632.8e-9` | vacuum wavelength λ (m) |
| `--amplitude` | `1` | incident amplitude A₀ (√(W/m²)) |
| `--slit-width` | `50e-6` | slit width a (m) |
| `--slit-separation` | `250e-6` | centre-to-centre separation d (m) |
| `--slit-height` | `500e-6` | slit height h (m), `inf` for infinitely long slits |
| `--distance` | `0.1` | aperture-to-screen distance z (m) |
| `--nx`, `--ny` | `2048` | grid size (powers of two); `ny = 1` needs `slit-height=inf` |
| `--dx` | `4e-6` | sampling pitch, same in x and y (m) |
| `--band-limit` | `true` | band-limit the transfer function against aliasing |
| `--output` | `out` | output directory |

### Outputs

- `intensity.pgm`: irradiance `|U|²` on the screen, linear grey scale from 0
  to its maximum, with +y pointing up.
- `phase.pgm`: wrapped phase `arg U`, with −π mapped to black and +π to white.
- `profile.svg`: `I/I₀` along `y = 0`, comparing the simulation with the
  analytic Fresnel solution.

It also prints a summary: sampling diagnostics, power balance, measured
against predicted fringe spacing, and the error against the Fresnel solution.
For the default configuration:

```text
grid             2048 × 2048 samples, pitch 4.000 µm, window 8.192 mm × 8.192 mm
slit sampling    a/dx = 12.5
Fresnel number   (d + a)²/(λz) = 1.422  (Fraunhofer regime needs ≪ 1)
band limit       f_lim = 6.467e4 1/m (52% of Nyquist 1.250e5 1/m)
power            screen / aperture = 0.981703
fringe spacing   λz/d = 0.2531 mm, measured 0.2533 mm (dark fringes, |x| ≤ 0.759 mm)
vs Fresnel       relative L2 intensity error 3.673e-3 at y = 0, |x| ≤ 2.681 mm
                 relative L2 intensity error 4.613e-3 over the whole window
```

## Code map

Each module is one stage of the pipeline, and each carries its own tests.

| file | role |
|---|---|
| `src/complex.rs` | complex numbers over `f64` |
| `src/fft.rs` | iterative radix-2 FFT, 1-D and 2-D |
| `src/field.rs` | sampling grid, complex field, plane-wave source, intensity, phase, power |
| `src/aperture.rs` | double slit with area-weighted pixel transmittance |
| `src/propagation.rs` | angular spectrum method with the band limit |
| `src/analytic.rs` | Fresnel integrals; Rayleigh–Sommerfeld, Fresnel and Fraunhofer references |
| `src/metrics.rs` | relative L2 errors, dark-fringe positions and spacing |
| `src/output.rs` | PGM and SVG writers |
| `src/config.rs` | parameters, defaults, `--name=value` parsing and validation |
| `src/validation.rs` | the `validate` studies |
| `src/main.rs` | CLI and the `simulate` pipeline |

## Documentation

- [docs/theory.md](docs/theory.md): the physical model, the numerical method,
  the reference solutions and their assumptions.
- [docs/validation.md](docs/validation.md): test coverage, convergence
  studies and their interpretation.

## Assumptions and limitations

- **Scalar theory.** The ASM makes no paraxial approximation, but
  polarisation is ignored, and the slit is modelled with Kirchhoff boundary
  conditions: the field is unchanged
  in the openings and zero on an infinitely thin, perfectly opaque screen.
  This is accurate for `a ≫ λ` (here `a ≈ 80 λ`) and away from the aperture
  (`z ≫ λ`). It is not a model of real screens with thickness or finite
  conductivity.
- **Ideal source.** The source is a monochromatic, fully coherent plane wave at
  normal incidence in vacuum. Finite bandwidth, partial spatial coherence and
  source size, which reduce fringe visibility in real experiments, are not
  modelled.
- **Periodic window.** The DFT makes the window periodic. Nothing is
  zero-padded implicitly: the window `nx·dx` must contain the diffracted
  light, and the band limit discards waves that would move more than half a
  window sideways (`tan θ > L/(2z)` on axis). The summary reports the
  fraction of power kept. With the default 8.2 mm window,
  1.8 % of the power is discarded and the intensity error is about 0.4 %.
- **Resolution and window are coupled.** Finer sampling represents wider
  angles, and at fixed `z` those need a wider window before the band limit
  stops cutting them (see validation study 2).
- **Exact reference only for infinitely long slits.** The 2-D path with
  finite slits is checked against the paraxial Fresnel solution, which is
  itself accurate to only about 2.5e-4 in intensity, and against the exact
  1-D model through a reduction test.
- **Phase in dark regions** is dominated by rounding where `|U| ≈ 0`, and it
  is shown as is.
- **Performance is not a goal.** The code is single-threaded with a textbook
  FFT, power-of-two sizes only, square pixels, one propagation step, and
  `z > 0` only. A 2048² field takes about 64 MB and the default run takes
  under a second. Memory scales as `nx·ny`, and a few full-size buffers are
  held at once.
