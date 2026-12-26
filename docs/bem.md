# Cabinet diffraction

[Box input](../examples/cabinet.json) · [Multiple radiators](../examples/cardioid.json) · [C++ API](../include/acusim/bem.hpp) · [Solver](../src/bem.cpp) · [Analytical checks](../tests/bem.cpp)

Use `bem.box_mm` for a centred box with one front patch. For multiple patches use [add_cabinet](../python/acusim/design.py). For a custom mesh use `vertices_mm`, ordered outlet IDs in `sources` and zero-based [i, j, k, tag] triangles. Tag −1 is rigid. Other tags index sources. Wind faces outward. Each component must be closed. Check intersections and patch areas separately.

[Panel checks](../src/panels.hpp) · [Pressure reconstruction](../src/reconstruction.hpp) · [Network adapter](../src/radiation.cpp)

One solve per frequency handles every unit-speed excitation. The adapter divides columns by patch area to obtain pressure per volume flow. Keep physical patches fixed when refining. Compare boundary and radiated power, then rerun the [cardioid check](../scripts/check_cardioid.py). The direct formulation can have spurious interior resonances. Limit 2,048 faces.
