# Validation

Validation works at two levels:

1. **Unit tests** (`make test`, 43 tests, under 1 s) check each building
   block against an independent result.
2. **Studies** (`make validate`, about 3 s) check the complete simulation
   against the exact Rayleigh–Sommerfeld solution and the analytical Fresnel
   and Fraunhofer predictions, including convergence in resolution and in
   window size.

The theory behind each reference is in [theory.md](theory.md). The tables
are printed by `make validate` and the test results by `make test`; the code
is deterministic. The two numbers marked *one-off* in the text come from a
single extra run of the same functions with a larger window, which
`make validate` does not repeat.

## 1. Unit tests

| module | what is checked | against |
|---|---|---|
| `complex` | arithmetic, overflow-safe division, polar form | hand values |
| `fft` | 1-D/2-D transforms for N = 1 … 1024, inverse round trip, Parseval | naive O(N²) DFT, to 1e-13·N |
| `aperture` | edge pixels half open; total open area for a pitch that does not divide the slit | geometry, to 1e-9 |
| `propagation` | `z = 0` is the identity; a plane wave on a DFT frequency gains exactly `e^{ik_z z}`; evanescent decay; power conserved when no wave is evanescent; `H(z₁)H(z₂) = H(z₁+z₂)`; band limit equals `tan θ = L/(2z)` on axis, bounds the sideways shift off axis and drops evanescent corners | closed forms, to 1e-12 |
| `analytic` | Fresnel integrals on both evaluation branches | A&S tables (10 digits), independent Gauss–Legendre quadrature (1e-12) |
| | Hankel expansion of `H₁⁽¹⁾` | quadrature of Bessel integral representations (1e-13) |
| | Rayleigh–Sommerfeld vs Fresnel at angles ≤ 3 mrad | each other (1e-5); the gap falls from 1.4e-3 to 4e-7 between z = 0.05 m and 1 m, at first roughly as `z⁻³` (paraxial phase error) |
| | Fresnel → Fraunhofer at `z = 2000 (d+a)²/λ`; envelope zero, dark fringes, peak `4a²/(λz)` | each other, closed forms |
| `metrics` | dark-fringe spacing under a sinc² envelope at a period that is not a multiple of `dx`; envelope zeros and band-limit-like ripple excluded for `d/a = 2.2` | exact period, to 2e-4 and 1e-3 relative |
| `validation` | second-order convergence to the exact solution; far-field Fraunhofer and `λz/d`; 2-D model with y-uniform slits equals the 1-D model | the studies below, in reduced form |
| `config`, `output` | parsing and rejection of invalid parameters; PGM bytes and orientation; SVG structure | hand values |

## 2. Studies (`make validate`)

All studies use the default geometry: $a = 50$ µm, $d = 250$ µm,
$\lambda = 632.8$ nm, $A_0 = 1$. Studies 1–3 use infinitely long slits
(`ny = 1`) so that the exact solution is available. Errors are relative L2
errors over $|x| \le (d+a)/2 + 2\lambda z/a$ (theory §5).

### 2.1 Resolution: convergence to the exact solution

$z = 0.1$ m, window $L = 131.072$ mm (large enough not to matter), and
$\Delta x$ halved at each step.

| dx (µm) | a/dx | field error | order | intensity error | order |
|---:|---:|---:|---:|---:|---:|
| 8.000 | 6.3 | 3.39e-2 | – | 6.27e-3 | – |
| 4.000 | 12.5 | 1.06e-2 | 1.68 | 2.43e-3 | 1.37 |
| 2.000 | 25.0 | 2.82e-3 | 1.91 | 1.54e-3 | 0.66 |
| 1.000 | 50.0 | 7.05e-4 | 2.00 | 3.86e-4 | 2.00 |
| 0.500 | 100.0 | 1.76e-4 | 2.00 | 9.66e-5 | 2.00 |
| 0.250 | 200.0 | 4.41e-5 | 2.00 | 2.42e-5 | 1.99 |
| 0.125 | 400.0 | 1.17e-5 | 1.92 | 6.47e-6 | 1.91 |

The ASM converges to the exact solution at **second order**, as expected from
area-weighted aperture sampling (theory §3). The error reaches 1.2e-5. At the
finest step the order dips to 1.92: 1.17e-5 instead of the 1.10e-5 that
second order predicts. Doubling the window to 262 mm (*one-off*) gives
1.20e-5, so this is not a window effect; it may be the start of a floor near
1e-5. On coarse grids the intensity error is not yet in the asymptotic regime, because errors partly cancel when $|U|^2$ is formed, so
its observed order is erratic there. About 25 samples per slit width give
0.3 % in the field.

### 2.2 Window size and the band limit

$z = 0.1$ m, $\Delta x = 1$ µm, with the comparison region fixed at
$|x| \le 2.681$ mm. The second column gives the window in units of the
envelope's full width $2\lambda z/a$.

| L (mm) | L/(2z·λ/a) | intensity error, band-limited | power kept | intensity error, no band limit |
|---:|---:|---:|---:|---:|
| 8.2 | 3.2 | 2.81e-3 | 0.976354 | 7.86e-2 |
| 16.4 | 6.5 | 8.05e-4 | 0.992519 | 3.66e-2 |
| 32.8 | 12.9 | 4.10e-4 | 0.998778 | 9.39e-4 |
| 65.5 | 25.9 | 3.86e-4 | 1.000000 | 3.86e-4 |
| 131.1 | 51.8 | 3.86e-4 | 1.000000 | 3.86e-4 |

- In small windows, the band limit discards the wide-angle light that cannot
  fit (power kept < 1), and the error grows as the window shrinks. Once the
  window is wider than about 13 envelope widths, the error reaches the
  resolution floor for $\Delta x = 1$ µm (3.86e-4, the same as in §2.1).
- Without the band limit, an under-sampled transfer function aliases and
  makes errors **28 times larger** for the smallest window. From
  $L = 65.5$ mm onwards the band limit ($4.9\times10^5$ 1/m) almost reaches
  the Nyquist frequency ($5\times10^5$ 1/m). What it still removes is
  invisible at six digits, and the two columns agree. At 131 mm it removes
  nothing.
- Resolution and window are coupled. Finer $\Delta x$ represents steeper
  waves, and at a fixed window the band limit has to cut them. For example,
  at $\Delta x = 0.25$ µm a 65.5 mm window (*one-off*) still limits the field
  error to 1.0e-4, while the 131 mm window of §2.1 gives 4.4e-5.

### 2.3 From the near field to the far field

$\Delta x = 1$ µm. Each row's window is at least $16\lambda z/a$ and 131 072
samples, rounded up to a power of two; the table lists the result, from 9.1
to 146 envelope widths $2\lambda z/a$. In every row the "vs exact" column
stays at the resolution floor of §2.1, so these windows are large enough;
this does not show that fewer widths would be. Distances are given in units
of the Fraunhofer distance $(d+a)^2/\lambda = 0.1422$ m. All errors are of
intensity except the Fresnel field error.

| zλ/(d+a)² | z (m) | L (mm) | L/(2z·λ/a) | ASM vs exact | ASM vs Fresnel | ASM vs Fraunhofer | Fresnel vs exact, field / intensity | measured / (λz/d) − 1 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.0356 | 131 | 145.6 | 4.34e-4 | 5.19e-4 | 2.55e-1 | 3.42e-3 / 2.63e-4 | +6.70e-5 |
| 1 | 0.1422 | 131 | 36.4 | 3.92e-4 | 4.66e-4 | 1.78e-2 | 5.68e-3 / 2.43e-4 | +2.24e-5 |
| 4 | 0.5689 | 131 | 9.1 | 4.00e-4 | 4.78e-4 | 1.26e-3 | 2.21e-2 / 2.53e-4 | +4.22e-5 |
| 16 | 2.2756 | 524 | 9.1 | 4.00e-4 | 4.78e-4 | 4.20e-4 | 8.74e-2 / 2.54e-4 | +7.83e-6 |
| 64 | 9.1024 | 2097 | 9.1 | 4.00e-4 | 4.78e-4 | 4.01e-4 | 2.90e-1 / 2.54e-4 | +1.71e-5 |

- **Exact solution:** the error is the same 4e-4 at every distance. It is the
  $\Delta x = 1$ µm resolution error, so the method is equally accurate in
  the near and far field.
- **Fresnel:** it agrees everywhere to within the ASM error plus its own
  paraxial error. Against the exact solution (penultimate column), that error
  is $O(\theta^2) \approx 2.5\times10^{-4}$ in intensity at these distances.
  The paraxial phase error $kz\theta^4/8$ does not show in intensity but
  dominates the field. Because the comparison region keeps the same angles
  ($\approx 2\lambda/a$) as $z$ grows, the Fresnel field error grows from
  3.4e-3 to 0.29 across this table.
- **Fraunhofer:** it fails in the near field (25 % error) and converges as
  $z$ grows. The error falls by a factor of 14 for every factor of 4 in $z$,
  so it scales as $\big((d+a)^2/(\lambda z)\big)^{1.9}$. The exponent is
  close to 2 because the aperture is symmetric: the neglected quadratic
  phase enters the field in quadrature, so it changes the intensity only at
  second order. From $16\,(d+a)^2/\lambda$ onwards the remaining difference
  is the simulation's own resolution error.
- **Fringe spacing:** the measured dark-fringe spacing matches $\lambda z/d$
  to better than 1e-4 at every distance.

### 2.4 Two dimensions with finite slits

$h = 500$ µm, $z = 0.1$ m, and the default 8.192 mm window with
$n \times n$ samples. The reference is the separable Fresnel field, compared
over $|x| \le 2.681$ mm, $|y| \le 0.503$ mm.

| n × n | dx (µm) | intensity error vs Fresnel | order | power kept |
|---:|---:|---:|---:|---:|
| 256 × 256 | 32.0 | 1.86e-1 | – | 1.000000 |
| 512 × 512 | 16.0 | 4.35e-2 | 2.10 | 1.000000 |
| 1024 × 1024 | 8.0 | 6.26e-3 | 2.80 | 1.000000 |
| 2048 × 2048 | 4.0 | 3.80e-3 | 0.72 | 0.981703 |

The 2-D path converges as the grid is refined until, at 2048², the 8.2 mm
window becomes the limit: the band limit discards 1.8 % of the power. This
matches the 1-D results. At 4 µm, the resolution error (§2.1, 2.4e-3) and
the error from a window of 3.2 envelope widths (§2.2, 2.8e-3) give
3.7e-3 when added in quadrature, close to the measured 3.8e-3. The `uniform_2d_slits_reduce_to_the_line_model` test also
shows that, with y-uniform slits, every row of the 2-D result equals the 1-D
result to 1e-12. That ties the 2-D code path to the exact solution.

## 3. Default simulation

`make run` (2048 × 2048, 4 µm, z = 0.1 m) measures a fringe spacing of
0.2533 mm against $\lambda z/d = 0.2531$ mm. Its intensity error is 3.7e-3
against the Fresnel solution along $y = 0$ and 4.6e-3 over the whole window,
with 98.2 % of the power kept. The window limits it, as §2.4 explains. The
1-D run in the README (131072 samples at 1 µm) brings the error down to
4.6e-4.

## 4. What is not validated

- Vector (polarisation) effects and real screen materials: outside the
  scalar Kirchhoff model.
- An exact reference for **finite** slits in 2-D: only the paraxial Fresnel
  solution and the 1-D reduction test are used.
- Partially coherent or polychromatic light: not modelled.
