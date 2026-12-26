# Acoustic kernels

The functions in [physics.hpp](../include/acusim/physics.hpp) use SI units,
RMS phasors and the positive-time convention `exp(+jωt)`. They have no
mutable state. Callers must supply positive areas, air properties, observation
distance and active filter cutoff, and nonnegative frequency, loss and length.

## Transfer through a duct

Both volume flows point downstream. Multiply the downstream column of
pressure and volume flow by the ABCD matrix to recover the upstream column.
Use `cylinder` for constant area, `conical` for a linear radius profile and
`exponential` for a linear profile of log area. The cylinder uses the inlet
area throughout. All three profiles have a closed form under the
[Webster approximation](https://euphonics.org/4-2-3-the-webster-horn-equation/).

Let `q = sqrt(area)`, `Z = ρc`, and `γ = loss + jω/c`. We assume

```text
p' = −γ Z U / q²
U' = −γ q² p / Z
y = q p
y'' = (γ² + q'' / q) y
```

For cylinders and cones, `q'' / q = 0`. For exponential horns it is the
square of the constant slope of log radius. Propagating the pair `(y, y')`
analytically avoids subdivision and works below the exponential horn cutoff.
With `v = L² (γ² + q'' / q)`, the functions used in the transfer matrix are

```text
s(v) = sinh(√v) / √v
d(v) = (cosh(√v) − s(v)) / v
```

For `|v| < 0.01`, series give the finite limits 1 and 1/3 without cancellation.
With zero attenuation, a real-valued path avoids complex trigonometry and
division. The loss parameter is amplitude attenuation in nepers per metre,
split symmetrically between series and shunt terms. It is an empirical model.
Avoid large products of loss and length, which make transfer matrices
ill-conditioned. Measured stuffing and thermoviscous losses can vary with
frequency.

The model assumes approximately plane cross-sectional pressure. A uniform
circular tube's first transverse mode cuts on around `ka = 1.84` where `a`
is radius and `k = ω/c`. Treat this as a warning threshold. Abrupt bends,
steps, strong flares, internal modes and noncircular sections can invalidate
the approximation earlier. Length is acoustic path length. Supply any desired
internal end correction explicitly and account for the external radiation
load already provided by the outlet.

## Radiation and pressure

Each outlet approximates a uniform circular piston on an infinite rigid
baffle. For `x = ka`, the dimensionless resistance and reactance are
`1 − J₁(2x)/x` and `H₁(2x)/x` respectively, where H denotes the Struve
function. Multiply their complex combination by `ρc / area` for the
acoustic impedance in Pa per m³/s. See the [baffled piston
reference](https://doc.comsol.com/6.3/doc/com.comsol.help.models.aco.baffled_piston_radiation/baffled_piston_radiation.html).

`far_field` returns the complex pressure per unit volume flow. For observation
distance `r`, source position `s`, and look direction `n` the expression is

```text
n = (sin(az) cos(el), sin(el), cos(az) cos(el))
b = ka sqrt(n_x² + n_y²)
p/U = (jρf/r) exp(−jk (r − n·s)) 2 J₁(b)/b
```

The API takes degrees. The pressure pattern has signed lobes, tends to 1
on axis and is set to zero behind the baffle. Add the complex pressures
before taking magnitudes. Use observation distances large compared to the
array size and the aperture's far-field distance. Source offsets change
phase only. Impedances are self loads. The model omits mutual loading,
finite baffle diffraction, room reflections and cone breakup.

### Reproducing the approximations

The polynomial fits avoid a special-functions dependency and share one
real kernel between pressure and impedance. The following Python code
regenerates the descending coefficients with mpmath. Set precision before
creating any high-precision constants.

```python
import mpmath as m
m.mp.dps = 55
def show(fn, n):
    coeff = m.chebyfit(fn, [-.5, .5], n)
    print(", ".join(format(float(c), ".17g") for c in coeff))
def x(t):
    return 4*m.sqrt(t+.5)
def z(t):
    return 8/m.sqrt(t+.5)
def reduced(t):
    a = z(t)
    h = m.besselj(1,a) + 1j*m.bessely(1,a)
    return h*m.sqrt(m.pi*a/2)*m.exp(-1j*(a-3*m.pi/4))
show(lambda t: (1-m.besselj(1,2*x(t))/x(t))/x(t)**2, 16)
show(lambda t: m.struveh(1,2*x(t))/x(t)**2, 16)
show(lambda t: m.re(reduced(t)), 14)
show(lambda t: m.im(reduced(t))/m.sqrt(t+.5), 14)
show(lambda t: m.struveh(1,z(t))-m.bessely(1,z(t)), 19)
```

Up to `ka = 4`, fitting the quotients by the leading powers preserves
low-frequency relative accuracy. Above that value the oscillatory part
is evaluated through a phase rotation and a fitted Hankel amplitude.
The remaining Struve-minus-Bessel-Y term is smooth.

## Source filters

`voltage` applies a signed RMS voltage, propagation delay and optional analog
second-order Butterworth or fourth-order Linkwitz–Riley response. The
fourth-order responses square the second-order transfer. They sum to unity
magnitude for matched low and high cutoffs with identical delay and polarity.
Actual acoustic crossover alignment also depends on driver phase, enclosure
loading, offset and relative sensitivity.

## Reproduce the checks

From the repository root, using a C++20 compiler and no additional libraries,

```sh
g++ -std=c++20 -O3 -Iinclude tests/physics.cpp -o /tmp/test-physics
/tmp/test-physics
g++ -std=c++20 -O3 -Iinclude bench/physics.cpp -o /tmp/bench-physics
/tmp/bench-physics
```

The tests integrate the piston kernel independently using composite
Gauss quadrature and compare the tapered duct formulas against
Richardson-extrapolated cascades of uniform cylinders. The benchmark
reports median kernel times over seven runs, with 1,024 points and 128
repetitions per run. It compares two C++ baselines on identical inputs.
The first baseline uses a direct Taylor recurrence. The second uses a
16-step staircase, an approximation, so its relative impedance disagreement
is reported too. These measurements exclude the network solve and I/O.

For context, [pyhorn](https://github.com/minipons/pyhorn/tree/main/pyhorn_core/pyhorn_physics)
uses transfer matrices for duct sections and cascades, and
[electroacPy](https://github.com/TomMunoz3772/electroacPy/blob/main/electroacPy/circuitSolver/components/acoustic.py)
uses Bessel and Struve functions for the radiator in a circuit model.
The implementations here are independent. The benchmark measures neither
of those projects.
