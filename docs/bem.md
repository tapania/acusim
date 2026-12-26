# Cabinet diffraction and mutual acoustic loading

Use the experimental exterior boundary element solver when the cabinet shape or the location of multiple radiators matters. It predicts complex far-field directivity and the pressure each radiating patch exerts on every other patch. The returned loads let the network recompute cone motion under this pressure. Small meshes are useful for design comparisons. Confirm close calls by refinement and measurement.

Use [horn3d](horn3d.md) for a dedicated throat, pressure and velocity matching at a shared aperture, thin walls and mirror-plane acceleration.

## Start with a cabinet

Add these fields to a one-outlet project. Set the outlet area to 80 cm² for this example and omit its position.

```json
{
  "bem": {"box_mm": [160, 200, 180], "divisions": 4},
  "hz": [100, 250, 400, 500],
  "angles_deg": [[0, 0], [45, 0], [90, 0], [180, 0]]
}
```

The box is centered at the origin. Its front points along +z. The dimensions are external width, height and depth. The enclosed air volume remains a separate network parameter. Choose realistic net litres after subtracting walls, driver, bracing and other occupied volume.

Each side has n by n rectangular cells split into triangles. The centered front patch extends across all cells except a margin of floor((n+1)/4) cells on each edge. Use **4, 8, then 12 divisions** to refine without changing the rectangular patch footprint, which occupies half the width and half the height. This sequence gives 192, 768 and 1,728 panels respectively. A different division count can change the physical model.

### Custom surface

Use a watertight, consistently oriented triangle mesh for a rounded cabinet, recessed driver, flared waveguide or multiway design. Only include surfaces in contact with exterior air. Cap a vent at the reference plane of the corresponding duct and tag the cap with its outlet. Duplicating the same duct in both models would count its load twice. A waveguide modeled in 3D should start at a tagged throat, with its opening joined to the outside of the cabinet.

The following minimal tetrahedron illustrates the format for two outlets. Four faces are too coarse for design predictions.

```json
{
  "bem": {
    "vertices_mm": [[0,0,0], [150,0,0], [0,150,0], [0,0,150]],
    "triangles": [[0,2,1,-1], [0,1,3,0], [0,3,2,1], [1,2,3,-1]],
    "sources": ["woofer","port"]
  }
}
```

- A triangle stores three zero-based vertex indices and a source index. Wind counterclockwise as seen from outside. Share identical vertex indices across adjoining triangles.
- Use -1 for rigid walls. Other tags index the sources array. Every named outlet must occur exactly once in that array and have at least one tagged triangle.
- The model assumes uniform outward **normal velocity** over a patch. A curved tagged surface expands normally on each face. To represent a translating rigid diaphragm, use a planar disk with the appropriate projected area.
- The mesh defines actual radiating area and position. Match each patch to the intended projected area or vent mouth. Ensure the driver model and network conserve volume flow.
- The solver supports up to 2,048 triangles and 64 source patches. Checks catch open edges, inconsistent winding, duplicate directed edges, invalid indices, zero-area faces and negative signed component volumes. Check separately for self-intersections, intersecting or nested cabinets, slivers, nonmanifold vertices and unresolved gaps.

## C++ basis and units

```cpp
#include "acusim/bem.hpp"
auto mesh = acusim::bem::box({.16, .20, .18}, 4);
auto geometry = acusim::bem::inspect(mesh);
auto basis = acusim::bem::solve(mesh, 400., {{0,0,1}, {1,0,0}});
double volume_flow = .001; // m^3/s RMS
auto p_front = basis.pressure[0] * (volume_flow / basis.area[0]);
```

The C++ API takes metres, hertz, kg/m³ and m/s. Direction vectors are normalized. For S patches, loading[i*S+j] gives mean pressure on patch i per m/s normal velocity on j. Similarly pressure[d*S+j] gives the pressure at probe d. Divide column j by area[j] in m² to obtain the response to unit volume flow. Use these complex columns to vary source gains, phases, delay and drive parameters without solving the exterior again. Rebuild the basis for changes to geometry, medium, frequency, observation directions or distance.

## Numerical method

With time convention exp(+iωt), k = ω/c, the outgoing Green function is G = exp(−ikr)/(4πr). Normals point out of the solid. Constant triangular elements and centroid testing give the exterior pressure system

```math
(\tfrac12 I-K)p=i\rho\omega V v,\quad
V=\int G\,dS,\quad K=\int \partial_{n_y}G\,dS.
```

The solver integrates near-panel static terms analytically using solid angles and edge integrals. A symmetric six-point triangle rule handles the remaining kernels. The far-field formula for unit direction d and range R is

```math
p_\infty(d,R)=\frac{e^{-ikR}}{4\pi R}
\int e^{ikd\cdot y}\left(i\rho\omega v(y)+ik(d\cdot n_y)p(y)\right)dS_y .
```

This extrapolates the asymptotic field to R. A nominal 1 m result therefore does not include finite-distance near-field effects.

### Work sharing

The solver assembles pressure coefficients directly and accumulates the single-layer operator only into active source columns. It uses row-pivoted elimination with all right-hand sides together. The general cost is quadratic in panel storage and cubic in factorization time.

For a mesh invariant under an exact half turn about the z axis, each face must have a rotated match and each source must map to a whole source. The solver checks these conditions. Pairing faces gives a matrix with block rows [A B] and [B A]. Adding and subtracting these rows yields independent systems A+B and A−B of half the dimension. The odd system vanishes for invariant sources. A mesh that fails the exact check follows the ordinary dense path.

### Accuracy and checks

Use a longest edge below roughly one eighth of a wavelength as a starting point, with several elements across each radiator and sharp feature. Compare **complex** pressures and loads under refinement. Near a cancellation null, compare absolute errors too. Collocation can introduce small reciprocity and passivity errors. This direct formulation is susceptible to spurious resonances at interior Dirichlet eigenfrequencies. A small pivot is diagnosed, but many ill-conditioned cases can still produce finite output. Investigate narrow peaks with nearby frequencies, alternative meshes and an independent stabilized solver. The method has no Burton–Miller stabilization, viscothermal boundary layers, wall flexibility, interior cavity field or nonlinear flow model.

The tests use a pulsating sphere of radius a with unit surface velocity. Its exact surface pressure is ρc ika/(1+ika), propagating by a exp(−ik(R−a))/R. At 432 panels, the worst relative complex errors over ka = 0.3, 1.5 and 2.4 and four probes were 0.81% for mean loading and 2.65% for field pressure. These are results for one benchmark geometry. The suite also tests refinement, superposition, orientation, translation phase, the low-frequency monopole limit, invalid inputs and dense versus symmetry-reduced equivalence.

```sh
g++ -std=c++20 -O3 -Iinclude src/bem.cpp tests/bem.cpp -o test-bem
./test-bem
g++ -std=c++20 -O3 -Iinclude src/bem.cpp bench/bem.cpp -o bench-bem
./bench-bem
```

The benchmark takes medians over five warm runs. It compares four separate solves to one shared basis at 550 Hz, with 432 panels and 181 probes. The shared case also exploits half-turn symmetry and returns cross-loads. The baseline uses the same implementation with a single active patch per solve. Both compute the same probe responses, verified in the benchmark. This measures the combined benefit on a favorable symmetric case.

## Design references

[BEAT Engine](https://github.com/JWSound/BEAT_Engine) illustrates multiple excitation columns per factorization and independent reference checks. [Mesh2HRTF NumCalc](https://www.oeaw.ac.at/en/ari/outreach/software/mesh2hrtf) illustrates constant-element collocation with stabilization and multipole acceleration. Acusim implements its own smaller direct formulation. No performance comparison against these packages is implied.
