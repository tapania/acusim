# Acoustic networks in C++

`Network` compiles the topology once. The common path handles the same small
pressure graph at every frequency. A second solver retains the mechanical and
electrical states explicitly for cross-checks, resonances and 3D loading.

```cpp
#include "acusim/network.hpp"
using namespace acusim;
Model m;
m.nodes = {{}, {.005}};       // front junction and 5 L sealed rear
m.drivers = {Driver{}};       // front = 0, back = 1
m.outlets = {Outlet{}};       // node 0, area = 0.008 m²
Network network(m);
Sample y;
network.solve(80., y);
Complex input_ohms = m.drivers[0].drive.volts / y.current[0];
m.nodes[1].volume = .007;
network.retune(m);            // reuses the plan and allocated workspaces
network.solve(80., y);
```

All C++ fields use SI units. The impedance expression above assumes an
unfiltered active driver, zero delay and nonzero current. In general divide
`physics::voltage(drive, hz)` by the coil current. Passive radiators have
zero motor constant and no circuit current.

Each sample stores complex RMS phasors with the positive time convention.
The order matches the input vector for each kind of component. Junction
pressures are Pa, diaphragm velocities are m/s, coil currents are A and
all duct and outlet flows are m³/s. Peak displacement in metres is
`sqrt(2) * abs(velocity) / (2*pi*hz)`.

Use one compiled network and sample per thread. Input models are copied.
Reusing a sample avoids allocating vectors in the frequency loop. Calling
`retune` with different counts or endpoints throws and retains the old
model. Construct a new network to change topology. The pressure graph
supports 64 nodes and up to 256 components in aggregate.

## Equations and orientation

The acoustics use a net **outgoing** flow balance at every node. The
compliant volume and leak at a node draw flow
`(s V / (rho c²) + leakage) p` where `s = j 2 pi f`. A zero-litre node
models a junction. Connect a driver's front to a separate junction with
an outlet for a directly radiating cone. A piston injects `Sd v` into
its front node and withdraws it from the back.

For a moving coil with dry mass and linear suspension,

```text
Ze I + Bl v                   = U
Zm v + Sd (p_front - p_back) = Bl I
Ze = Re + s Le
Zm = Rms + s Mmd + 1/(s Cms)
```

Eliminating both current and velocity gives a Norton source
`Sd Bl U / (Ze Zm + Bl²)` and a parallel admittance
`Sd² Ze / (Ze Zm + Bl²)`. This includes the effect of acoustic loading on
electrical impedance. Specifying an air-loaded moving mass in place of
dry mass would count some of that load twice.

A reciprocal duct maps `(p_to, q_out)` to `(p_from, q_in)` using the
transfer matrix `[A B; C D]`. Both flows are positive downstream.
The two **outgoing** flows therefore use the pressure matrix
`[D -1; -1 A] / B`, exploiting `AD - BC = 1`. Its poles near a half
wavelength belong to the representation. The augmented path keeps
`q_out` as an unknown to avoid dividing by `B`.

Ordinary outlets use independent self impedances of baffled circular
pistons. The external field can instead supply a complete impedance
matrix via `network.solve_loaded(hz, y, Z)`. The flat array is row-major
with one row and column per outlet, in the same order as `m.outlets`.
Entry `Z[i*n+j]` is the area-averaged pressure on patch i per unit
outward volume flow at j. This **replaces** every analytical piston
impedance. The external model should also supply matching field transfers.

## Performance and verification

- The symbolic pass tracks each node's remaining neighbors in one 64-bit
  word. It eliminates minimum-degree nodes first, propagates fill edges
  and emits the exact scatter offsets for a packed upper triangle. Branches
  and chains typically have linear solve cost in the number of nodes.
  Dense graphs can still take cubic time.
- The fast path assembles complex symmetric nodal equations and uses
  unpivoted elimination with a stored scaled row. It reconstructs currents,
  cone velocities and port flows. Each solution is checked against node
  flow balance and original component equations. The check uses local
  relative scaling of 1e-9 plus small absolute floors in the equation's
  units. A small backward error cannot bound forward error near a pole.
- The fallback uses independent equation assembly with row normalization,
  column unit scaling and partial pivoting. It runs at dangerous pivots,
  near singular element transformations, after failed residual checks or
  when a full external matrix is supplied. Force this solver with
  `solve(hz, y, true)`, and inspect `used_reference()` after a solve.
  A singular or unresolved system throws instead of silently injecting
  damping. Output sample contents should be ignored on exceptions.

### Reproduce

From the repository root with GCC or Clang,

```sh
g++ -O3 -std=c++20 -Iinclude src/network.cpp tests/network.cpp -o /tmp/test_network
/tmp/test_network
g++ -O3 -std=c++20 -Iinclude src/network.cpp bench/network.cpp -o /tmp/bench_network
/tmp/bench_network
```

Tests include a closed-form sealed impedance, lossless power conservation,
a half-wave duct, passive resonance, even and odd mutual loads, retuning,
invalid models and seeded multi-loop graphs. Different solvers share the
same duct and radiation formulas, so see [the physics checks](physics.md)
for independent tests of those expressions.

The benchmark alternates execution order, checks paired sums, and reports
median single-thread nanoseconds per frequency across seven rounds. Its
241 frequencies run from 20 to 640 Hz. The sealed baseline gets a
progressively subdivided 1.3 m rear horn with a second outlet. It times
the complete frequency solve with an existing compiled topology and a
warm sample buffer. It excludes parsing, construction, far-field projection
and serialization. This measures the benefit over Acusim's own augmented
solver on sparse layouts. A run in a shared Linux environment on an
AMD EPYC 9V74 with GCC 14.2 and the flags above gave these timings.
Other architectures and denser graphs can behave quite differently.

| Rear duct segments | Fast ns/point | Augmented ns/point | Ratio |
|---:|---:|---:|---:|
| 0 | 228 | 480 | 2.11× |
| 1 | 435 | 1,087 | 2.50× |
| 6 | 1,182 | 4,241 | 3.59× |
| 24 | 3,144 | 32,315 | 10.28× |
| 60 | 8,531 | 383,386 | 44.94× |

The tested sweeps needed zero fallbacks. For this particular straight
flare one conical segment already suffices. The subdivisions exercise
scaling with the number of junctions.

### Design references

The component-stamping approach was informed by the
[electroacPy circuit solver](https://github.com/TomMunoz3772/electroacPy/blob/main/electroacPy/circuitSolver/solver.py).
[BEAT Engine](https://github.com/JWSound/BEAT_Engine) and
[Boundary Lab](https://github.com/JWSound/boundary-lab) demonstrate
coupling acoustic regions and electrodynamic transducers and retaining
a reference path. These implementations were studied as designs.
Acusim's network solver is independent C++ code. Its bit-mask graph updates
follow the compact state approach of [Sudoku](https://github.com/tapania/sudoku).
The structural fast path with original-equation checks and general fallback
adapts the strategy used in Shtuka-SAT.
