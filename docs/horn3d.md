# 3D horns

[Starter design](../examples/horn3d.json) · [Python loft](../python/acusim/design.py) · [C++ API](../include/acusim/horn3d.hpp) · [Solver](../src/horn3d.cpp) · [Measured checks](../studies/horn3d/README.md)

```sh
build/acusim validate @horn3d
build/acusim horn-mesh @horn3d > build/surface.json
build/acusim polar @horn3d > build/cuts.json
```

Use one throat outlet. `sections_mm` rows give [z, full width, full height, exponent, centre x, centre y]. Start at z = 0. Exponent 2 gives an ellipse, 0 a rectangle. Both offsets are optional together. The loft moves the mouth to z = 0. Positive `shell_mm` adds a transverse offset, lip and closed back for a free horn. Otherwise the mouth sits in an infinite baffle.

## Custom surfaces

Replace the entire `horn3d` object with the mesh export. The solver uses supplied xyz vertices directly. Triangle rows are [i, j, k, tag] with zero-based indices. See [an arched mouth](../studies/horn3d/measure.py) and [orientation checks](../tests/horn3d.cpp).

| Mount | Tag and outward orientation |
|---|---|
| `baffle` | −1 inner wall, 0 throat, 1 aperture at z = 0 facing +z. Enclose air. |
| `free` with aperture | −1/0/1 enclose air. The same aperture and 2 outer skin enclose the obstacle. List aperture triangles once. |
| `free` without aperture | −1 walls and 0 throat enclose the solid. Supply air `volume_l`. |

## Checks

- [Surface reconstruction](../src/reconstruction.hpp) fits tangential pressure slopes. Normal velocity remains constant per panel. The coupled model matches pressure and normal velocity across the aperture.
- Refine both station count and even `cells`. Check for self-intersections, thin gaps and slivers. Up to 12,288 faces and 3,072 unknowns after verified mirror reduction. Set `symmetry` to 0 for an unreduced control.
- Set `trace` to 1 for complex `surface_pa` in face order and aperture velocity ratios in aperture order. Stay off boundaries with finite probes. Compare [power and coverage](polar.md) across grids.
- Rigid walls, lossless air and a uniform inlet exclude diaphragm modes, phase plugs and distortion. Free horns can exhibit spurious exterior resonances. Check isolated spikes on another mesh.
