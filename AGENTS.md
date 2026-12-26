# Working with Acusim

Run `make -j4 all python` and `export PYTHONPATH="$PWD/python"`. Use `build/acusim list` for designs and `build/acusim catalog` for task pipelines. Read [units and constraints](docs/design.md).

1. Copy a design with `build/acusim example NAME > build/design.json`. Replace illustrative drivers, record air-mass assumptions and set the drive, band, limits and search bounds.
2. Run `validate` before a sweep. Inspect `warnings`, mesh resolution and actuator areas. Run `diagnose` for extrema, `analyze` for bandwidth and limits, `polar` for coverage.
3. Check `optimize` output at `best.feasible`. Replay the returned `design` with `reference` on a denser frequency grid. The reference checks the network only. Refine the geometry separately, keeping radiator areas fixed. Check power and report measurement gaps.

## Changing code

- [Public C++](include/acusim) uses SI, RMS and exp(+jωt). Keep conversions in [project.cpp](src/project.cpp). Update [schema](src/schema.cpp), [examples](examples) and [tests](tests) together.
- Run `make -j4 test` and `make -j4 bench`. Check new formulas independently and accelerations against their reference.
- For horns run `python studies/horn/replicate.py` and `python studies/horn3d/validate.py`. For cabinet changes run `python scripts/check_cardioid.py`. See [reproduction commands](docs/results.md).
