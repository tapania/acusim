# Acoustic networks

[SI data model](../include/acusim/model.hpp) · [C++ API](../include/acusim/network.hpp) · [Implementation](../src/network.cpp) · [Checks](../tests/network.cpp) · [Benchmark](../bench/network.cpp)

Create a `Network` per worker, reuse its `Sample`, and `retune` only with the same topology. Positive cone motion injects flow at the front. Duct flows point downstream at both ends. Outlet flow radiates out of the system.

`solve` uses sparse pressure elimination, verifies the original component balances and falls back to the augmented system. Pass `reference=true` to force that system. `solve_loaded` takes the entire row-major pressure/volume-flow matrix, including diagonal terms. See [radiation adapter](../src/radiation.cpp) and [reciprocal pistons](../include/acusim/pistons.hpp).

[Scoring](../src/study.cpp) and [search](../src/optimize.cpp) reuse the acoustic basis across drive and network changes. Rebuild it when geometry, frequency or medium changes.
