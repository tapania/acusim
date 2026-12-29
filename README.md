# Acusim

Small-signal loudspeaker simulation and design search. The CLI and Python bindings use the same C++20 solvers.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
build/acusim list
build/acusim validate @horn3d
build/acusim polar @horn3d > build/polar.json
build/acusim optimize @reflex --best | build/acusim diagnose -
```

Build with GNU Make, a C++20 compiler, threads and Python 3.10+ with development headers. Use `python -m pip install .` for the package or `'.[fit]'` for measurement fitting.

## Floorstanding speaker design

[Run Pilari II](studies/pilari/README.md) · [Design search, calibration and measurements](docs/studio.md) · [Thermoviscous slit example](examples/slit.json)

```sh
# With the Python extension, NumPy and SciPy
python -m acusim.studio design --head studies/pilari/head.csv --out build/pilari --screen
```

## Choose a model

| Task | Editable input | Implementation |
|---|---|---|
| Sealed or vented box | [sealed](examples/sealed.json), [reflex](examples/reflex.json) | [Network](src/network.cpp), [box sizing](python/acusim/box.py) |
| Coupled pistons | [passive](examples/passive.json) | [Mutual impedance](src/pistons.cpp) |
| Ducts and tapped horns | [tapped](examples/tapped.json) | [Transfer matrices](include/acusim/physics.hpp) |
| Round horn in a baffle | [horn](examples/horn.json) | [Axisymmetric FEM](src/horn.cpp) |
| 3D horn or waveguide | [horn3d](examples/horn3d.json) | [Interior and exterior BEM](src/horn3d.cpp) |
| Cabinet diffraction | [cardioid](examples/cardioid.json) | [Exterior BEM](src/bem.cpp) |
| Passive crossover | [two-way](studies/crossover/two_way.json) | [Circuit and parts search](src/crossover.cpp) |

## Agent workflow

Use `@name`, a JSON file or `-` for stdin. Run `example NAME` for a design, `catalog` and `job NAME` for complete tasks. Check `warnings` and `summary.feasible`. Search returns `best.feasible` and a replayable `design`. The CLI writes JSON to stdout by default and errors to stderr with exit 2.

- [Design contract](docs/design.md) · [Schema](src/schema.cpp) · [Cross-field validation](src/project.cpp)
- [Python API](python/acusim/__init__.py) · [Runnable builders](scripts/builders.py) · [C++ headers](include/acusim)
- [Workflow index](docs/workflows.md) · [Tests and benchmarks](docs/results.md) · [Agent instructions](AGENTS.md)

## Accuracy

Run `make -j4 test` and `make -j4 bench`. Compare mesh and frequency refinements before trusting peaks or nulls. The models assume linear operation. Check driver data, wall rigidity, losses and the actual prototype.

[3D horn measurements](studies/horn3d/README.md) · [Round horn measurements](studies/horn/README.md) · [Driver and enclosure comparisons](studies/replication/README.md) · [Lumi VII](studies/lumi/README.md)
