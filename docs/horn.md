# Round horns

[Design](../examples/horn.json) · [Python profiles](../python/acusim/design.py) · [C++ API](../include/acusim/horn.hpp) · [Solver](../src/horn.cpp) · [Tests](../tests/horn.cpp) · [Measurements](../studies/horn/README.md)

Use one uniform throat drive and a circular mouth flush in an infinite baffle. Each `wall_mm` station is [axial distance, radius]. Start at zero and increase the axial coordinate. Match outlet area to the inlet disk within 0.1%. See [profile search](../studies/horn/coverage.py).

- Omit `modes` and `elements` for automatic resolution. Refine radial order, axial elements and wall sampling separately. Limits are 28 modes and mouth ka ≤ 80.
- Finite `points_mm` use the mouth centre as origin. Use z > 0, or z = 0 outside the disk. Near the mouth the Rayleigh integral uses rings around the microphone projection. Check [near-field tests](../tests/test_radiation.py).
- `z_normalized` is inlet impedance times throat area divided by ρc. `mouth_velocity_ratio` holds modal coefficients relative to throat speed. Compare flux, impedance and polar cuts when refining.
- Use [3D](horn3d.md) for a finite shell or asymmetric profile. Both solvers assume linear propagation in lossless air.
