# Theory

This note sets out the physical model, how it is discretised, and the
reference solutions it is checked against. Symbols: wavelength $\lambda$,
wavenumber $k = 2\pi/\lambda$, slit width $a$, centre-to-centre separation
$d$, slit height $h$, propagation distance $z$, grid pitch $\Delta x$, grid
size $N_x \times N_y$, and window $L = N\Delta x$. All quantities are in SI
units and stored as `f64`.

## 1. Physical model

**Scalar monochromatic field.** A single Cartesian field component is
written $E(x,y,z,t) = \mathrm{Re}\{U(x,y,z)\,e^{-i\omega t}\}$. With this
time convention, waves travelling towards $+z$ carry $e^{+ikz}$. In vacuum
the complex amplitude satisfies the Helmholtz equation

$$(\nabla^2 + k^2)\,U = 0 .$$

$U$ is measured in $\sqrt{\mathrm{W/m^2}}$, so the irradiance is
$I = |U|^2$. The constant $n\varepsilon_0 c/2$ is absorbed into the unit.
When the field does not depend on $y$ (infinitely long slits, `ny = 1`), the
power is reported per metre of $y$.

**Source** (`Field::plane_wave`). A plane wave at normal incidence,
$U_\text{inc} = A_0$, with $I_0 = A_0^2$ and its phase reference on the
plane $z = 0$.

**Aperture** (`DoubleSlit`). The field is set by Kirchhoff boundary
conditions on an infinitely thin, opaque screen at $z = 0$:
$U(x,y,0) = t(x,y)\,U_\text{inc}$, where $t = 1$ inside the two rectangles
$|x \mp d/2| < a/2,\ |y| < h/2$ and $t = 0$ elsewhere. This holds when
$a \gg \lambda$ and the field is evaluated many wavelengths behind the
screen.

## 2. Angular spectrum method

Decompose the aperture field into plane waves,

$$A(f_x,f_y) = \iint U(x,y,0)\,e^{-i2\pi(f_x x + f_y y)}\,dx\,dy .$$

Each plane wave $e^{i2\pi(f_x x + f_y y)}$ solves the Helmholtz equation
when multiplied by $e^{ik_z z}$ with
$k_z = 2\pi\sqrt{\lambda^{-2} - f_x^2 - f_y^2}$. That gives

$$U(x,y,z) = \iint A(f_x,f_y)\,H(f_x,f_y;z)\,e^{i2\pi(f_x x + f_y y)}\,df_x\,df_y,
\qquad H = e^{i 2\pi z\sqrt{\lambda^{-2} - f_x^2 - f_y^2}} .$$

For $f_x^2 + f_y^2 > \lambda^{-2}$ the square root is imaginary and $H$
becomes the evanescent decay $e^{-2\pi z\sqrt{f_x^2+f_y^2-\lambda^{-2}}}$.
Given the field on $z = 0$, this is the exact outgoing solution of the
Helmholtz equation in $z > 0$. It is mathematically equivalent to the first
Rayleigh–Sommerfeld integral and makes **no paraxial approximation**
(`propagation::transfer_function`).

## 3. Discretisation

**Grid** (`Grid`). Sample $(i,j)$ sits at
$x_i = (i - N_x/2)\Delta x$ and $y_j = (j - N_y/2)\Delta x$, so the optical
axis is a sample. The DFT stands in for the Fourier transform, with
frequencies $f_k = k/L$ in FFT order. Propagation is a convolution, so the
choice of origin does not matter and no `fftshift` is needed. The DFT makes
the window **periodic**: light leaving one edge comes back in at the other.
The window therefore has to contain the diffracted light; nothing is
zero-padded implicitly.

**Aperture sampling** (`DoubleSlit::transmittance`). Each pixel's
transmittance is the fraction of its $\Delta x \times \Delta x$ area that lies
inside a slit. The sampled aperture then has the exact open area for any
pitch. For a sampled cell average, the aperture spectrum is multiplied by
$\mathrm{sinc}(f\Delta x) = 1 - (\pi f \Delta x)^2/6 + \dots$, so the error
is $O(\Delta x^2)$. Validation study 1 measures this second-order
convergence.

**Transfer-function sampling and the band limit** (`within_band_limit`).
$H$ is sampled at spacings $\Delta f_x = 1/L_x$ and $\Delta f_y = 1/L_y$.
Sampling it without aliasing requires its phase
$\varphi = 2\pi z\sqrt{\lambda^{-2} - f_x^2 - f_y^2}$ to change by at most
$\pi$ between neighbouring samples:
$|\partial\varphi/\partial f_x|\,\Delta f_x \le \pi$, and likewise in $y$.
With $u = \lambda f_x$, $v = \lambda f_y$ and $q_{x,y} = 2z/L_{x,y}$, this
is a pair of ellipses:

$$u^2(q_x^2 + 1) + v^2 \le 1 \qquad\text{and}\qquad u^2 + v^2(q_y^2 + 1) \le 1 .$$

$H$ is set to zero outside them. On an axis ($v = 0$) this is Matsushima &
Shimobaba's limit (*Opt. Express* 17, 19662, 2009),

$$f_\text{lim} = \frac{1}{\lambda\sqrt{(2\Delta f\,z)^2 + 1}}$$

(`band_limit_frequency`). Their paper applies it per axis, as a square in the
frequency plane, but that square's corners violate the condition; the
ellipses also hold off-axis. Geometrically, every kept plane wave moves at
most half a window sideways along each axis over the distance $z$, so aliased
copies cannot reach the region of interest. Both ellipses lie inside
$u^2 + v^2 \le 1$, so every evanescent wave is dropped, which is harmless for
$z \gg \lambda$. The price is that steeper light is discarded, and `simulate`
reports the power kept. The original method also pads the window by a factor
of two; here the user's window plays that role. Without the band limit,
under-sized windows give errors of several percent (validation study 2).

**FFT** (`fft.rs`). An iterative radix-2 Cooley–Tukey transform, unscaled
forward and $1/N$ inverse. Twiddle factors are evaluated directly, not by
recurrence, so rounding errors do not accumulate. The 2-D transform applies
the 1-D transform to every row and then every column.

**Observables** (`Field`). Irradiance $|U|^2$, wrapped phase
$\arg U \in (-\pi, \pi]$, and power $\sum |U|^2\,\Delta x^2$.

## 4. Reference solutions

### 4.1 Rayleigh–Sommerfeld (exact, infinitely long slits)

In two dimensions $(x,z)$ the outgoing Green's function is
$\tfrac{i}{4}H_0^{(1)}(kr)$, and the first Rayleigh–Sommerfeld integral is

$$U(x,z) = \frac{ikz}{2}\int U(\xi,0)\,\frac{H_1^{(1)}(kR)}{R}\,d\xi,
\qquad R = \sqrt{(x-\xi)^2 + z^2}.$$

It solves the same boundary-value problem as the ASM, so the ASM must
converge to it as $\Delta x \to 0$ and $L \to \infty$.
`analytic::rayleigh_sommerfeld_field` evaluates it with composite 5-point
Gauss–Legendre quadrature, with each panel spanning at most 0.5 rad of the
phase $kR$. It uses the large-argument expansion
$H_1^{(1)}(u) \approx \sqrt{2/(\pi u)}\,e^{i(u-3\pi/4)}\sum_{k=0}^{3} i^k a_k u^{-k}$
with $a_k = 1, 3/8, -15/128, 105/1024$ (DLMF 10.17.5), whose error is
$O(u^{-4})$, below $10^{-23}$ for $kz \sim 10^6$. The tests check the
expansion against independent quadrature of the Bessel integral
representations to $10^{-13}$.

### 4.2 Fresnel (paraxial) diffraction

Expanding $R \approx z + (x-\xi)^2/(2z)$ turns each rectangle into a product
of one-dimensional integrals with a closed form in the Fresnel integrals
$C, S$:

$$F(x; c, w) = \frac{1}{\sqrt{i\lambda z}}\int_{c-w/2}^{c+w/2} e^{i\pi(x-\xi)^2/(\lambda z)}\,d\xi
= \frac{1-i}{2}\big[E(t_2) - E(t_1)\big],$$

where $E = C + iS$ and $t_{1,2} = \sqrt{2/(\lambda z)}\,(c \mp w/2 - x)$.
The double slit gives

$$U_\text{Fresnel}(x,y,z) = A_0\,e^{ikz}\,\big[F(x;-\tfrac{d}{2},a) + F(x;\tfrac{d}{2},a)\big]\,F(y;0,h),$$

with $F(y) = 1$ for $h = \infty$. `analytic::fresnel_integrals` uses the
power series for $|x| < 1.5$ and, above that, the continued fraction for the
complementary error function evaluated by the modified Lentz method
(*Numerical Recipes*, 3rd ed., §6.8). It agrees with tabulated values to
their ten digits and with independent quadrature to $10^{-12}$.

The formula is valid at any Fresnel number but only for small angles. Its
phase error is about $kz\theta^4/8$ and its amplitude error (obliquity,
$1/r$) is $O(\theta^2)$. For the default geometry over the comparison region
of §5, validation §2.3 measures about $2.5\times10^{-4}$ in intensity against
the exact solution for $0.036\ \text{m} \le z \le 9.1\ \text{m}$. Over that
range the region keeps roughly the same angles ($\approx 2\lambda/a$), and
the field error grows with $z$ from 3.4e-3 to 0.29. These figures do not
extend to shorter distances. There the aperture's own extent makes the
angles in the region larger, and the Fresnel error grows quickly: 0.5 % in
intensity at $z = 5$ mm and 5 % at $z = 1$ mm (one-off comparison with the
exact solution). It must not be read as an ASM error.

### 4.3 Fraunhofer (far-field) diffraction

When $z \gg (d+a)^2/\lambda$, the aperture's quadratic phase can also be
dropped. From the asymptotic form of the integral in §4.1, with
$r = \sqrt{x^2+z^2}$, $\sin\theta = x/r$ and $f = \sin\theta/\lambda$:

$$I_\text{Fraunhofer}(x,z) = A_0^2\,\frac{\cos^2\theta}{\lambda r}\,
\big[2a\,\mathrm{sinc}(af)\cos(\pi d f)\big]^2,\qquad \mathrm{sinc}(u) = \frac{\sin\pi u}{\pi u}.$$

For small angles this is the textbook
$I \approx \frac{4a^2 A_0^2}{\lambda z}\,\mathrm{sinc}^2\!\big(\frac{ax}{\lambda z}\big)\cos^2\!\big(\frac{\pi d x}{\lambda z}\big)$:

- the **fringe spacing** is $\Delta x = \lambda z/d$;
- the **single-slit envelope** has its first zeros at $x = \pm\lambda z/a$;
- when $d/a$ is an integer (5 by default), the orders $m = \pm d/a, \dots$
  are missing.

### 4.4 Measuring fringe spacing

`metrics::fringe_spacing` averages the spacing of the **dark** fringes. Each
minimum is located to sub-sample accuracy with a three-point parabola. In
the far field, the dark fringes are the zeros of
$\cos^2(\pi d\sin\theta/\lambda)$, and the single-slit envelope does not
move them. The envelope does pull the bright fringes towards the axis: by
about 3 % of a period at $m = \pm 2$ for $d/a = 5$. So bright-fringe spacing
would be biased even in an exact far field.

The search covers $|x| \le \min(3p,\ \lambda z/a - p/4)$ with $p = \lambda z/d$
(`metrics::fringe_search_half_width`). The upper bound keeps the zeros of the
single-slit envelope, which are not interference fringes, out of the count
when $d/a < 3$. Because $d > a$, the two fringes at $\pm p/2$ are always
included. A minimum also counts only if no lower minimum lies within $p/2$.
This rejects small ripple, for example from the band-limit cut-off, that
creates extra local minima on dim parts of the pattern, while still allowing
spacings within ±50 % of $p$ to be measured.

## 5. Error measure

Comparisons use the relative L2 error
$\lVert u - u_\text{ref}\rVert_2 / \lVert u_\text{ref}\rVert_2$ on the
samples, either of the complex field ("field error") or of the irradiance
("intensity error"). Unless stated otherwise, it is evaluated over
$|x| \le (d+a)/2 + 2\lambda z/a$: the aperture plus two envelope widths,
where almost all of the light falls and angles stay modest.
