# Reproduce the checks

Run `make -j4 all python` and `export PYTHONPATH="$PWD/python"` from the checkout. Compare timings on the same host and inspect numerical differences.

| Command | Evidence |
|---|---|
| `make -j4 test` | [Native and Python tests](../tests) |
| `make -j4 bench` | [Kernel, network, search and radiation benchmarks](../bench) |
| `python scripts/check_cardioid.py` | [Fixed geometry](../scripts/check_cardioid.py) · [Polar figure](cardioid.svg) |
| `python studies/horn/replicate.py` | [Round horn data and independent FEM](../studies/horn/README.md) |
| `python studies/horn3d/validate.py` | [Freestanding and baffled horns](../studies/horn3d/README.md) |
| `build/acusim diagnose studies/lumi/check.acusim.json` | [Lumi VII numerical replay](../studies/lumi/README.md) |

See [physical driver and enclosure checks](../studies/replication/README.md) for additional inputs. The sparse [network](../src/network.cpp) uses bit masks for elimination planning and verifies the component equations. [Search](../src/optimize.cpp) reuses drive columns and prunes by nonnegative score bounds.
