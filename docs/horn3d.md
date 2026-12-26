# Three-dimensional waveguides and freestanding horns

`horn3d` solves the 3D Helmholtz equation with triangular boundary elements. The model accepts a full surface with arbitrary coordinates. No axial or mirror symmetry is required. The driver, rear chamber, filters and upstream ducts remain in the acoustic network. Use one throat outlet. The horn operator replaces its piston radiation. Omit `xyz_mm`, `bem`, `boundary` and `horn`.

## Start with an editable loft

```sh
make -j4 all python
build/acusim example horn3d > build/design.json
build/acusim horn-mesh build/design.json > build/surface.json
build/acusim simulate build/design.json --csv > build/sweep.csv
build/acusim polar build/design.json > build/cuts.json
```

`sections_mm` is a sequence of [z, full width, full height, exponent, centre x, centre y]. The final three fields are optional. Give both offsets or neither. Start at z = 0 and increase strictly. The C++ mesher shifts the final station to z = 0, placing the throat at negative z. All microphone coordinates use that shifted frame. The default exponent 2 makes an ellipse. Zero gives an exact rectangle. Values 1–64 give the superellipse |2x/width|ⁿ + |2y/height|ⁿ = 1 around the offset centre. Connect corresponding vertices with triangles. Include enough stations for straight sections as well as bends.

```python
import acusim as ac
from acusim.design import horn3d_profile

d = ac.example("horn3d")
d["horn3d"] = horn3d_profile(
    "oblate_spheroid", 50, (180, 100), 110,
    segments=16, cells=12, exponent=4, shell_mm=6
)
d["hz"] = [800, 1600, 2400]
d["horn3d"]["trace"] = 1
surface = ac.horn_mesh(d)
result = ac.simulate(d)
for r in ac.polar(d, step_deg=2, sphere_order=16)["samples"]:
    print(r["hz"], r["horizontal_beamwidth_deg"], r["vertical_beamwidth_deg"],
          r.get("power_error_fraction"))
```

The Python builder accepts conical, exponential or oblate spheroidal tapers and a round inlet. `offset_mm=(x,y)` displaces the inlet relative to the mouth. The outlet area should match the throat disk. The actual triangulated area converts volume flow into velocity. The loader warns at a 1% difference and rejects a 5% difference. Use dry driver mass and account for any adapter ahead of the driver separately.

- `cells` is an even number of face divisions per transverse side, 2–48. There are 4 × cells vertices around a station. Refine both cells and the axial station count.
- Zero or missing `shell_mm` gives an infinite rigid baffle. Positive `shell_mm` generates an exterior skin by increasing each half-dimension by this amount, with a flat rim and closed back. This is a transverse offset. Actual wall thickness normal to a flare varies.
- `symmetry` defaults to 1. The solver tests exact x and y reflections and their product, vertex by vertex and triangle by triangle including boundary tags. It ties only equivalent degrees of freedom. Use 0 for an unreduced numerical control.
- Set `trace` to 1 to return complex RMS `horn.surface_pa` in mesh face order and `horn.mouth_velocity_ratio` in aperture face order. Each ratio is outward mouth velocity per unit throat speed. These are local samples, unlike the polynomial coefficients in the round solver.
- `points_mm` replaces `angles_deg` and `distance_m`. Sample inside the air column or outside the body. Stay off the boundaries, including the artificial aperture. The baffled exterior requires positive z. A freestanding horn also supports side and rear probes.
- `z_pa_s_m3`, `z_normalized`, plane-wave `reflection`, `radiated_w` and `throat_peak_m_s` follow the [round horn definitions](horn.md). `radiated_w` uses input power. `normalized_power_error` compares the real throat loading to aperture flux in normalized units. On `polar`, `power_error_fraction` compares separately integrated far-field power with throat power when the latter is positive. Inspect both. Power balance alone cannot certify angular accuracy.
- Geometry is fixed during network optimization. Reuse its acoustic basis for driver, crossover or chamber changes. Regenerate the basis for each geometry candidate.

## Custom 3D surfaces

`ac.horn_mesh(d)` returns a replacement for `d["horn3d"]`, also available with `horn-mesh`. Edit the vertices for nonplanar mouths, curved walls or an asymmetric exterior. Use xyz triples in `vertices_mm` and [i, j, k, tag] in `triangles` with zero-based indices. Coordinates are used as supplied. No shift is applied to custom meshes.

| Mount | Faces | Orientation |
|---|---|---|
| `baffle` | −1 inner wall, 0 throat, 1 mouth | Enclose air. Mouth faces +z at z = 0. |
| `free` with a shared aperture | −1 inner wall, 0 throat, 1 aperture, 2 external skin including lip and back | Tags −1/0/1 enclose the horn air. Tags 1/2 enclose the exterior obstacle. Wind outward in both. List the shared aperture once. |
| `free` without an interface | −1 rigid solid, 0 throat | Wind the whole solid outward, including the recessed internal walls. Supply `volume_l` for the horn air. |

All closed surfaces need consistent shared edges and positive signed volumes. Check separately for self-intersections, overlaps, slivers, unresolved gaps and incorrect face tags. The two-domain free formulation avoids testing the interior wall immediately against the opposite face of a thin shell. The single-domain formulation is useful as a separate check on sufficiently thick structures.

## Integral equations and numerical checks

Assume a stationary medium, linear harmonic response, RMS and exp(+iωt). With pressure divided by ρc, write S and K for the single and double layer using G = exp(−ikR)/(4πR). The normal derivative is with respect to the source point. The interior normal points out of the air and exterior normals out of the closed obstacle. Both aperture normals point out of the horn. For unit inward throat velocity the equations on the interior boundary are

$$
(\tfrac12 I+K_i)p_i+ik S_{iM}v_M=ik S_{iT}\mathbf{1}.
$$

For a free horn the equations on the exterior surface are

$$
(\tfrac12 I-K_e)p_e-ik S_{eM}v_M=0 .
$$

A shared aperture pressure and a shared outward velocity enforce both transmission conditions. An infinite baffle instead uses the half-space Rayleigh load $p_M=2ik S_{MM}v_M$. The free-space alternative without an interface uses the exterior equation with the prescribed throat source. Neither approach projects the solution onto separate 2D sections.

The solver uses constant elements, centroid testing, analytical static near terms and six-point quadrature for the remaining kernels. A pivoted dense elimination solves for complex pressure and velocity. Finite probes use the full layer potentials. Directional probes use their far limits. The [C++ API](../include/acusim/horn3d.hpp) uses SI units and returns impedance and pressure per unit volume flow. Do not mix the normalized face pressures in C++ with actual RMS field pressures in JSON.

### Limits

Up to 12,288 triangles and 3,072 independent unknowns after symmetry reduction. Each interface panel adds a velocity unknown. Limit surface traces to 500,000 panel-frequency pairs. The solver caps simultaneous matrix allocations and reuses a frequency solution for all angles. Memory grows quadratically and dense elimination cubically with independent unknowns.

Aim for six or more elements per shortest wavelength using the longest edge. Refine around the lip, corners and throat. Recheck beamwidths, pressure and impedance on another mesh. `reference` changes the network solve only. Exterior direct BEM can suffer from irregular frequencies. Check isolated spikes, abrupt beam changes, negative resistance and large power mismatches. The model assumes a single uniform normal piston, rigid boundaries and a lossless medium. A flexible diaphragm, phase plug, leaks, thermoviscous loss and high-level distortion require additional modeling.

See [measured comparisons and limits](../studies/horn3d/README.md).
