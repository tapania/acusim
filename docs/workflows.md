# Acusim 0.2 feature study and checks

This study focused on a complete speaker-design cycle. A feature qualified for this release when it could be expressed as a reproducible agent job, with a stated physical model and a numerical check. Each row represents implemented functionality. These are independent implementations of engineering methods. No third-party solver is invoked.

| Workflow studied | Acusim implementation | Check |
|---|---|---|
| [Scimpy](https://github.com/maqifrnswa/scimpy), [REW](https://roomeqwizard.com/help/help/html/thielesmall.html) | [FRD/ZMA interchange, microphone comparison and two-sweep identification](measure.md) | 80 seeded synthetic drivers, added mass, sealed load, outliers, varying grids and a separate 12 L fixture |
| [QSpeakers](https://github.com/be1/qspeakers), [speakarbuilder](https://github.com/David12752/speakarbuilder) | [Qtc or net volume, Fc and F3, port count and end loading, panel cut list](box.md) | Reconstructed gross dimensions and a 44.8 Hz cone minimum for a 45 Hz two-port target |
| [Klippel LR-2](https://www.klippel.de/fileadmin/klippel/Files/Know_How/Literature/Papers/Voice_Coil_%20Impedance_04.pdf) | [Extra lossy coil branch](analysis.md) in both fit and native network | Independent blocked-cone impedance, fit to generated complex sweeps and predictions on an unseen load |
| [KFilter6](https://github.com/erdies/kfilter6), [Passive XO Studio](https://github.com/Mekonik/passive-xo-studio) | [Loaded RLC crossovers, component dissipation and discrete search](crossover.md) | Blocked-cone closed form, power balance, coupled chambers, induced currents, independent exhaustive enumeration |
| [VituixCAD](https://kimmosaunisto.net/Software/VituixCAD/VituixCAD_help_20.html), [pyhorn](https://github.com/minipons/pyhorn) | [Phase, group delay, impedance extrema, bandwidth and linear output envelope](analysis.md) | Known delay on an uneven grid, analytical amplitude and power scaling, suppressed phase at nulls |
| [Spinorama](https://measurements.spinorama.org/docs/04_library.html), [AutoEQ](https://docs.rs/autoeq-cea2034/latest/src/autoeq_cea2034/lib.rs.html) | [Angular coverage, sound power, directivity, listening window, early reflections and predicted in-room response](polar.md) | Baffled-piston power, known directivity patterns, grid convergence, comparison against the augmented solver across all nine built-ins |
| [AKABAK field observations](https://randteam.de/AKABAK3/AKABAK-Introduction.html) | [Finite microphone positions and planar pressure samples](space.md) | Exact axial piston, independent off-axis quadrature, pulsating spheres and long-range convergence |
| [Pyroomacoustics](https://pyroomacoustics.readthedocs.io/en/pypi-release/pyroomacoustics.room.html), [REW](https://www.roomeqwizard.com/REWhelp.pdf) | [Image paths, listening positions, modes, Sabine estimate, impulse and step](space.md) | First wall and floor image solutions, path counts, symmetry, phase cancellation, DFT reconstruction, time shifts and passive room replay |
| [Lumi enclosure sensitivity](../studies/lumi/README.md) | [Stratified tolerance runs, endpoint ranking, SPL envelopes and worst-case replay](analysis.md) | Individual augmented replays, seeded strata, worker independence and an eight-parameter study on Lumi VII |

Coverage stops at the documented models. For instance, finite point sampling assumes an existing closed exterior mesh. It does not import CAD or remesh an assembly. The room model uses finite specular paths. A predicted spatial curve does not establish a listening preference or reproduce a measured room. Measurements are imported from files. The simulator does not control measurement hardware.

## Run the checks

```sh
make -j4 all python
export PYTHONPATH="$PWD/python" OPENBLAS_NUM_THREADS=1
make -j4 test
make -j4 bench
python studies/crossover/benchmark.py
python studies/polar/benchmark.py
```

For the complete set, use Python 3.10+ with NumPy and SciPy installed. The core library and installed extension work without those optional packages. The driver fit tests skip if they are missing.

The Linux x86-64 release run passed 65 Python/CLI tests and the native physics, network and BEM tests. A separate address and undefined-behavior sanitizer build passed the native suites and the new CLI jobs. A wheel built from the source distribution ran all nine workflow examples in an isolated install. With the Lumi VII archive available, `verify.py` produced the same verification JSON as the previous version, and `drivers.py` evaluated 256 additional parameter sets.

### Timings

These are local warmed end-to-end comparisons with the same Acusim engine. The separate-call baseline generates substantially more JSON and repeats shared setup. The ratios measure how much work an agent can save by using a single batch call. They do not measure speed relative to the reference software in the table.

| Experiment | Separate calls | Combined call | Ratio |
|---|---:|---:|---:|
| 27 crossover combinations × 121 frequencies | 634.11 ms | 33.77 ms | 18.78× |
| Two-way, 502 directions × 121 frequencies | 381.42 ms | 44.85 ms | 8.50× |
| BEM cardioid, 502 directions × 11 frequencies | 562.16 ms | 259.44 ms | 2.17× |

The best component selection agreed with exhaustive individual reports. The largest angular or power comparison difference was 4.3 × 10⁻¹⁴ dB. Timings change with system load. See the [polar notes](polar.md) for a second run. The separate [kernel benchmarks](results.md) report performance and error for the numerical algorithms themselves.
