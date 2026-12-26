# Acusim

Design and search small-signal loudspeakers from JSON, Python or C++20. A single model connects driver voltage, diaphragm motion, air pressure, port flow and directional sound. The native CLI and Python extension run the same C++ engine.

**Try the gradient bass array.** Two independently driven woofers face opposite directions on a 160 × 200 × 360 mm cabinet. Search 512 sets of gain and delay, then simulate the best settings with the original acoustic coupling intact.

```sh
make -j4
build/acusim optimize @cardioid
build/acusim optimize @cardioid --best | build/acusim simulate - --csv > array.csv
```

![Simulated gradient bass array with normalized polar response and absolute SPL at seven held-out frequencies](docs/cardioid.svg)

On a finer 768-triangle mesh, the selected settings produced **14.2–15.5 dB front-to-back difference** at seven new frequencies between 98 and 203 Hz. The largest change in that difference from the 192-triangle grid was 0.105 dB. The side response gets louder relative to the front at higher frequencies. This is a linear simulation of hypothetical drivers. [Reproduce the experiment and see its limits](docs/results.md).

## Lumi VII

[Reproduce a two-way active floorstander](studies/lumi/README.md) with a vented bass chamber, a resistive slotted head, coupled acoustic loads and two 48 kHz biquad cascades. The included 24-frequency refinement check runs offline. The full study uses the original design archive.

```sh
build/acusim diagnose studies/lumi/check.acusim.json
```

`diagnose` locates response extrema and reports excursion, current, voltage, input power and duct speed peaks with their frequencies. Set `goal.band_hz` to score a passband while retaining overload checks across the sweep. [Compare a measured trace](docs/design.md#measurement-comparison) to separate gain offset from response shape.

## Build

Use GNU Make, a C++20 compiler with floating-point `from_chars` and `to_chars`, POSIX threads, and Python 3.10+ to embed the examples. The native executable runs without Python. The extension requires CPython development headers. Tested with GCC 14.2 and CPython 3.12 on Linux x86-64.

```sh
make -j4            # build/acusim and build/libacusim.a
make -j4 python     # import from this checkout with PYTHONPATH=python
make -j4 test       # C++ tests and CLI / Python integration
make -j4 bench      # kernel, network, search and exterior benchmarks
python -m pip install .  # install the Python package into the active environment
```

No third-party numerical library or runtime Python dependency is required. The JSON reader is a [vendored, modified json11](vendor/json11/README.md) with its [MIT notice](vendor/json11/LICENSE.txt). The numerical implementation is independent.

## Agent workflow

```sh
build/acusim list
build/acusim schema > design.schema.json
build/acusim example reflex | python3 -m json.tool > design.json
build/acusim validate design.json
build/acusim diagnose design.json
build/acusim simulate design.json --summary
build/acusim optimize design.json > search.json
python3 -c 'import json; r=json.load(open("search.json")); print(r["best"],r["values"])'
build/acusim optimize design.json --best > winner.json
build/acusim reference winner.json --csv > check.csv
```

Use `@name` for an embedded example or `-` for stdin. Commands emit JSON on stdout unless `--csv` is selected. Errors go to stderr as JSON with exit 2. A completed search can report `feasible: false`. Check this flag. The `--best` shortcut only emits a design when all sampled limits pass. Keep the full search record for its settings, warnings and diagnostics.

| Built-in example | Design question |
|---|---|
| [sealed](examples/sealed.json) | How much does net volume affect excursion and bass response? |
| [reflex](examples/reflex.json) | What straight vent length suits the box and driver? |
| [passive](examples/passive.json) | How much moving mass should the radiator have? |
| [bandpass](examples/bandpass.json) | Can two chambers and a single vent cover a specified passband? |
| [quarterwave](examples/quarterwave.json) | Where should a driver tap a damped line? |
| [tapped](examples/tapped.json) | How do two driver taps couple through an expanding horn? |
| [two_way](examples/two_way.json) | What crossover, gain and delay flatten a monitor? |
| [cabinet](examples/cabinet.json) | How does sound wrap around a finite enclosure? |
| [cardioid](examples/cardioid.json) | Can a second woofer reduce backward radiation? |

## Python

```python
import acusim as ac

box = ac.example("reflex")
box["goal"].update(max_litres=10, max_duct_m_s=12, budget=512)
r = ac.optimize(box)
print(r["values"], r["best"])
if r["best"]["feasible"]:
    winner = r["design"]
    winner["sweep"]["points"] = 1001
    print(ac.simulate(winner, summary=True))
```

Use `ac.examples()`, `ac.schema()` and `ac.validate(design)` for discovery. All calls accept and return ordinary Python data. The extension releases the GIL for native work. One call per sweep or search amortizes conversion. For inner loops, use [the C++ API](docs/network.md). [Python builders](docs/builders.md) convert Thiele–Small parameters, route a 3D polyline into duct sections and generate closed cabinet meshes with named radiators.

## How to choose a model

1. Start with a pressure network and baffled pistons for quick exploration. Driver feedback, straight and tapered ducts, coils, passive radiators and crossovers run on a compact compiled graph.
2. Add [exterior BEM](docs/bem.md) when diffraction, rear radiation or mutual loading matters. Acusim solves one source basis per frequency and feeds the complex pressure loads back into the acoustic network.
3. Recheck on a denser frequency grid and finer mesh. Inspect motion, port speed and power outside the target band. Confirm with measurements before committing to tooling.

The first release models linear pistons, uniform chambers and 1D duct propagation. It lacks interior acoustic FEM, structural cone or cabinet modes, arbitrary passive electrical circuits, turbulent flow, thermal compression and manufacturing geometry checks. Exterior BEM is experimental and can show spurious interior resonances. The project is suitable for screening and hypothesis testing. It has no measurement validation or head-to-head AKABAK benchmark.

[Design format](docs/design.md) · [Physics](docs/physics.md) · [Network solver](docs/network.md) · [Exterior solver](docs/bem.md) · [Benchmarks](docs/results.md) · [Agent instructions](AGENTS.md)
