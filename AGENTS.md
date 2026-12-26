# Working with Acusim

When designing a speaker, start with `make -j4`, `build/acusim list` and `build/acusim catalog`. Read [the design contract](docs/design.md) for units, bounds and model limits.

1. Choose the closest topology. Use `build/acusim example tapped | python3 -m json.tool > design.json` for an editable copy. Keep the original template intact when working on a new design.
2. Replace hypothetical driver data with documented inputs. Record source, air-mass correction and uncertain parameters in `notes`. Check net air volumes and duct lengths separately from external dimensions.
3. Set the frequency range, angles, RMS drive, target and explicit physical limits. Remove stale `goal.vary` entries when changing the topology. Specify each initial search value within its range.
4. Run `build/acusim validate design.json` and `build/acusim simulate design.json --summary`. Inspect warnings. Use `build/acusim optimize design.json` to search. Check `best.feasible`, rejected trials, settings and tradeoffs before adopting the returned `design`.
5. Check the winner on a denser grid, beyond the design band, and at plausible driver and manufacturing tolerances. Force the augmented network with `build/acusim reference winner.json --csv`. For 3D experiments, preserve radiator footprints across refinements. Report simulation assumptions and measurement gaps.

For a single round horn in a large baffle, start from `@horn` and read [horn physics and resolution](docs/horn.md). Run `PYTHONPATH=python python3 studies/horn/replicate.py` after changing its acoustics. Check angular convergence and complex load independently of driver settings.

For noncircular horns or finite shells, start from `@horn3d`. Check [surface tags and field coordinates](docs/horn3d.md), compare aperture and sphere power, and run `PYTHONPATH=python python3 studies/horn3d/validate.py` for the hardware comparison.

For code changes, the public C++ headers use SI units, RMS phasors and exp(+jωt). JSON unit conversions belong in `src/project.cpp`. Update `src/schema.cpp`, examples and tests together for contract changes. Use `make -j4 test` and `make -j4 bench`. Compare both correctness and timing against a named reference. Check changes to acceleration against the augmented solver and include an independent analytical test for new physical formulas. See [Python builders](docs/builders.md) and [the experiment](docs/results.md).

For a complete task input, run `build/acusim job NAME`. Use `analyze` to locate the limiting component and `tolerance` to test physical uncertainty. With passive filters inspect `crossover` limits and use the fixed `search.job` circuit for directivity. The room path calculation is separate from the polar predicted-room curve. See [workflow checks](docs/workflows.md) and [measurement import](docs/measure.md).
