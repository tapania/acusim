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

## Agent workflows in 0.2

Run `build/acusim catalog` to discover nine complete job inputs. Each `job` prints editable JSON. Jobs and designs can be piped through stdin. Use `ac.catalog()` and `ac.job(name)` in Python.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
build/acusim job box | python -m acusim.box - --design-only | build/acusim analyze -
build/acusim job parts | build/acusim crossover - > build/selected.json
build/acusim job room | build/acusim room - > build/seats.json
```

| Goal | Starter job | Command or module |
|---|---|---|
| Size a sealed or vented cabinet and cut panels | `box` | [python -m acusim.box](docs/box.md) |
| Locate passband edges, phase, delay and limiting component | `analyze` | [analyze](docs/analysis.md) |
| Check passive networks, source impedance and component dissipation | `crossover` | [crossover](docs/crossover.md) |
| Select discrete passive values under electrical and acoustic limits | `parts` | [crossover](docs/crossover.md) |
| Evaluate listening window, horizontal and vertical coverage, power and room estimate | `polar` | [polar](docs/polar.md) |
| Map pressure at finite xyz coordinates | `field` | [simulate](docs/space.md) |
| Compare seats, wall reflections, room modes and decay estimates | `room` | [room](docs/space.md) |
| Inspect band-limited impulse and step response | `impulse` | [impulse](docs/space.md) |
| Rank parameter sensitivity and replay a worst case | `tolerance` | [tolerance](docs/analysis.md) |

Use [python -m acusim.measure](docs/measure.md) to read and write FRD/ZMA files, compare a microphone sweep, or fit a driver from two complex impedance sweeps. See [the feature study](docs/workflows.md) for the numerical checks, source tools, assumptions and comparison timings.

```python
import acusim as ac
choice = ac.crossover(ac.job("parts"))
if choice["summary"]["feasible"]:
    circuit = choice["search"]["job"]
    model = circuit.pop("design")
    polar = ac.polar(model, crossover=circuit)
    print(choice["search"]["values"], choice["summary"]["min_ohm"])
    print(polar["samples"][0]["listening_window_db"])
```

## 3D horns

[Build a 3D waveguide](docs/horn3d.md) from transverse sections or an arbitrary tagged surface. The solver couples the inner air to a flush aperture or a freestanding shell. It handles different horizontal and vertical coverage, curved lips, displaced throats and rear radiation from the free horn.

```sh
make -j4 all python
build/acusim polar @horn3d > build/cuts.json
build/acusim horn-mesh @horn3d > build/mesh.json
PYTHONPATH=python python3 studies/horn3d/validate.py
```

[Measured comparison](studies/horn3d/README.md) against 36 anechoic beamwidths from two Electro-Voice horns gave mean absolute differences of 4.8° horizontally and 8.3° vertically. The geometry was reconstructed from sketches. A separate check on two circular horns gave 0.72 dB RMS over 108 off-axis levels.

## Baffled round horns

```sh
build/acusim simulate @horn --csv > build/horn.csv
build/acusim polar @horn > build/pattern.json
PYTHONPATH=python python3 studies/horn/coverage.py --out build/horns
```

[Shape a waveguide](docs/horn.md) with a conical, exponential, tractrix, oblate spheroidal or custom profile. The axisymmetric Helmholtz solver couples the air inside the flare to a radiating half-space and the electrical driver. [Reproduce the external checks](studies/horn/README.md). Against 144 off-axis readings digitized from Post and Hixson's experiments, the RMS difference was 0.89 dB. The axial pressure coefficient still shows a level offset of roughly 3 dB.

## Checks against public speaker data

[Reproduce the external benchmarks](studies/replication/README.md) using two physical measurement sources, digitized LTspice and WinISD plots, and a published reflex tuning. The native driver accepts optional frequency-dependent suspension compliance and coil losses. On the SEAS L16RNX, holding out an entire added-mass sweep gave 1.56% and 1.85% relative complex impedance RMS error in the two tests from 10 Hz to 1 kHz. Fitting the same band and extrapolating above 1 kHz performed poorly.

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

The C++ solver and normal Python bindings have no third-party numerical dependencies. Driver fitting and selected studies use NumPy and SciPy. Install the optional dependencies with `python -m pip install '.[fit]'`. The JSON reader is a [vendored, modified json11](vendor/json11/README.md) with its [MIT notice](vendor/json11/LICENSE.txt). The numerical implementation is independent.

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
| [horn3d](examples/horn3d.json) | How does an elliptical inlet transition to a rounded rectangular beam? |
| [horn](examples/horn.json) | How does the flare change the beam, throat impedance and diaphragm travel? |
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
3. Choose the [axisymmetric horn](docs/horn.md) for a single circular aperture in a large baffle when the radial pressure distribution matters.
4. Use [3D horns](docs/horn3d.md) for arbitrary flares or freestanding shells and compare both polar cuts.
5. Recheck on a denser frequency grid and finer mesh. Inspect motion, port speed and power outside the target band. Confirm with measurements before committing to tooling.

The network uses linear pistons, uniform chambers and 1D duct propagation. The horn domain also resolves radial waves. General 3D interior FEM, structural cone or cabinet modes, turbulent flow, thermal compression and detailed assembly checks remain outside its scope. Exterior BEM is experimental and can show spurious interior resonances. The project is suitable for screening and hypothesis testing. External checks so far cover selected small-signal drivers, enclosures and baffled round horns. There is no head-to-head AKABAK benchmark.

[Design format](docs/design.md) · [Physics](docs/physics.md) · [Network solver](docs/network.md) · [Exterior solver](docs/bem.md) · [Benchmarks](docs/results.md) · [Agent instructions](AGENTS.md)
