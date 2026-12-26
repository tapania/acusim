# Design a baffled round horn

Use this model for a rigid circular waveguide with a single throat. It couples a uniform throat velocity to the **area-averaged pressure** acting back on the driver. Pressure can vary across the horn, including at the throat. The mouth radiates into a half-space bounded by an infinite rigid plane. A network of one-dimensional ducts remains useful for folded bass paths and taps.

```sh
make -j4 all python
build/acusim example horn | python3 -m json.tool > build/my-horn.json
build/acusim simulate build/my-horn.json --csv > build/my-horn.csv
build/acusim polar @horn > build/horn-polar.json
build/acusim diagnose @horn
```

[The example](../examples/horn.json) uses a hypothetical motor, a sealed rear chamber and a direct piston. Use the dry mechanical mass and account for any chamber or adapter between the diaphragm and throat. Adding an extra piston radiation load or mouth end correction would count radiation twice.

For a noncircular mouth, an offset inlet or a freestanding horn use [the full 3D solver](horn3d.md).

## Specify the wall

```json
{
  "horn": {
    "wall_mm": [[0, 25], [25, 25], [200, 100]],
    "modes": 12,
    "elements": 80
  }
}
```

Each pair gives axial position and **radius** in millimetres. This fragment adds a 25 mm straight inlet before a 175 mm cone. Start at zero, increase z strictly, and keep radii positive. The wall interpolates radius linearly between stations. There may be 2–513 stations and no overhangs. The only outlet's `area_cm2` must match the throat disk within 0.1%. Omit outlet offsets, `bem` and `boundary`. Interior driver nodes and chambers still use the network rules.

```python
import acusim as ac
from acusim.design import horn_profile

d = ac.example("horn")
for shape in ("conical", "exponential", "tractrix", "oblate_spheroid"):
    d["horn"] = horn_profile(shape, 25, 100, 175, segments=64, modes=14, elements=96)
    s = ac.simulate(d)["samples"][-1]
    b = ac.polar(d, step_deg=2, sphere_order=32)["samples"][-1]
    print(shape, s["hz"], s["horn"]["z_normalized"], b["horizontal_beamwidth_deg"])
```

The tractrix uses its natural length if omitted. Specifying another length stretches the axial coordinate. `oblate_spheroid` uses a hyperbolic meridian with squared radius linear in squared axial distance. The profile builder leaves driver and throat areas untouched.

Use [coverage.py](../studies/horn/coverage.py) to compare smooth curves against angular targets. For each fixed wall, `optimize` and `tolerance` can reuse the radiation solution across network trials. Change wall geometry in an outer loop so each new shape gets a fresh acoustic solve.

## Read the result

- `angles_deg` gives the far field extrapolated to `distance_m` from the mouth centre. The axis is +z. The rear field is zero. Use `polar` to integrate power and check the listening window and beamwidth. A deep narrow null can require a finer angular grid.
- For finite microphone distance replace both angles and distance with `points_mm`, e.g. `[[0,0,1000],[500,0,866.0254]]`. The origin is at the mouth. The Rayleigh integral accepts z ≥ 0 and range ≥ 1.5 mouth radii to avoid singular quadrature.
- Each sample's `horn` gives `z_pa_s_m3` (mean input pressure divided by volume flow), `z_normalized` (multiplied by throat area and divided by ρc) and plane-wave pressure `reflection` = (z−1)/(z+1) for normalized z. Pairs are [real, imaginary]. The reflection interpretation presumes a plane-wave feed.
- `mouth_velocity_ratio` contains the complex velocity coefficients in the radial basis below, divided by mean throat speed. The first is mean mouth speed divided by mean throat speed. Multiply by the area ratio to get the volume-flow ratio.
- `radiated_w` uses the real throat impedance and squared RMS input flow. `throat_peak_m_s` is the peak axial throat speed. Both `goal.max_duct_m_s` and `goal.max_litres` account for the horn. The speed limit does not bound local velocity everywhere in the flare.
- `normalized_power_error` is the absolute difference between real normalized throat impedance and the equivalent outgoing flux at the mouth. Power balance catches implementation and conditioning problems. It cannot certify spatial convergence.

## Physics

The linearized momentum and continuity equations for a stationary, uniform fluid give
$\nabla p=-i\omega\rho\mathbf v$ and $\nabla\cdot\mathbf v=-i\omega p/(\rho c^2)$
with RMS phasors and $e^{+i\omega t}$. Eliminating velocity gives the Helmholtz equation with $k=\omega/c$. For pressure divided by $\rho c$ the weak form is

$$
\int_V (\nabla q\cdot\nabla p-k^2 qp)\,dV
=-ik\int_{\partial V}q v_n\,dS .
$$

Rigid walls contribute no flux. Outward normal velocity is −1 at the driven inlet. The computed pressure is the unit-velocity response. At the mouth both pressure and normal velocity must match the outgoing half-space solution.

Let $a(z)$ be the radius and $t=(r/a)^2$. Expand pressure in $B_n=\sqrt{2n+1}P_n(2t-1)$, orthonormal under the disk average $\int_0^1 dt$. Use continuous quadratic finite elements along z. Differentiating at fixed physical radius gives $\partial_z|_r=\partial_z|_t-2t(a'/a)\partial_t$ and $\partial_r=2\sqrt t\,\partial_t/a$. Keeping the slope terms couples radial orders on a flare. One radial function recovers Webster's plane-wave equation. Higher orders resolve curved fronts and evanescent modes.

For mouth radius $b$, write $K=kb$. The disk-averaged Hankel transform of each basis function is
$H_n(x)=(-1)^n\sqrt{2n+1}\,2J_{2n+1}(x)/x$.
Projecting the outgoing plane-wave impedance $k/k_z$ onto these transforms gives the full dimensionless mouth load. With $F(x)=H_n(x)H_m(x)$,

$$
Z_{nm}=\frac K2\left[
\int_0^K F(\sqrt{K^2-u^2})\,du
+i\int_0^\infty F(\sqrt{K^2+u^2})\,du
\right].
$$

The first integral carries radiated power. The second accounts for stored energy. The outgoing branch has negative imaginary axial wavenumber. The solver subtracts an analytically integrated static kernel from the evanescent tail, then uses composite Gauss quadrature. It keeps all mutual terms and loads the interior with the inverse matrix. The far pressure follows from the same Hankel transforms. Finite probes integrate $i\rho\omega v\exp(-ikR)/(2\pi R)$ over mouth area with path length R specific to each source point.

[The C++ API](../include/acusim/horn.hpp) uses SI units. `solve` takes direction cosines relative to +z. `solve_points` takes xyz positions. Both return complex pressure per unit throat volume flow. The banded solver uses partial pivoting with real elimination until a pivot can reach a complex boundary row. With E elements and M radial functions, interior memory scales as $O(EM^2)$ and work as $O(EM^3)$. Frequencies can run concurrently. All angles share one solve.

## Resolution and scope

1. Start with automatic resolution by omitting `modes` and `elements`. Use the metadata for actual element count and elements per shortest wavelength. Each wall segment is subdivided to respect the requested step. The requested count is a lower bound.
2. Refine the wall sampling, radial order and axial mesh. Compare complex throat impedance, level and off-axis lobes over the full design band. Inspect peaks on a denser frequency grid. `reference` checks the network with the **same** horn operator.
3. Supported bounds are 1–28 radial functions, 1–512 requested elements, up to 768 after subdivision, and mouth ka ≤ 80. The largest ka values can exceed the available radial resolution. Warnings indicate when to reduce the band or seek a larger model. A solver that runs can still be under-resolved.
4. The inlet assumes uniform normal motion. A phase plug, a real compression driver, asymmetry or a multimode feed may change it. The model omits non-axisymmetric modes, thermoviscous and nonlinear losses, flexible walls, edge diffraction from a finite cabinet and the rear exterior. A free-standing, rectangular or folded horn needs different boundary conditions.

See [external measurements and convergence](../studies/horn/README.md) for the numerical evidence and a remaining level discrepancy.
