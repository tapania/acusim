# Directivity, coverage and spatial response

Use `polar` to see where a design radiates, whether coverage changes abruptly at a crossover and whether the room estimate tracks the direct sound. It solves the design once at each frequency and projects the resulting coherent sum onto all the requested directions.

```sh
make -j4 all python
build/acusim polar @cardioid > build/array-polar.json
build/acusim polar @two_way > build/monitor-polar.json
```

```python
import acusim as ac
import json
from pathlib import Path

d = ac.example("cardioid")
r = ac.polar(d, step_deg=5, sphere_order=16)
for s in r["samples"]:
    print(s["hz"], s["horizontal_beamwidth_deg"], s["front_to_back_db"], s["spdi_db"])

job = json.loads(Path("studies/crossover/two_way.json").read_text())
d = job.pop("design")
passive = ac.polar(d, crossover=job)
```

CLI input can be a plain design or a wrapper with a `design` object and optional keys below. For Python, supply the design as the first positional argument and options as keywords. Normal project validation applies. `polar` replaces the design's original observation angles or finite observation points with far-field directions while preserving its network. All frequencies are reported. This operation does not search for settings or evaluate overloads. Check `diagnose` or `crossover` separately.

| Option | Meaning |
|---|---|
| `step_deg` | 1, 2, 5 or 10 degrees between cut samples. Default 5. |
| `beam_drop_db` | Positive level drop from on-axis used for coverage. Default 6, range 0.01–60. |
| `sphere_order` | Multiple of 4 from 4 to 48. Default 12. Only for generated fields. |
| `crossover` | [Passive circuit](crossover.md) options without the nested design. Use the fixed options in `search.job` after component search. Replaces the individual drives. |
| `horizontal_probes`, `vertical_probes` | Both required for imported boundary data only. See below. |
| `probe_distance_m` | Optional radius only for imported far-field pressure, enabling a conversion to watts. |

## Read a sample

The shared `angles_deg` vector runs from −180° through +180° inclusive. Zero faces +z. Positive horizontal angles turn toward +x. Positive vertical angles turn toward +y. The two endpoints coincide at the back. A vertical angle of +150° means 30° above the rear direction. It corresponds to the ordinary design probe [180, 30].

Each row of `samples` has the following results at `hz`.

- `horizontal_db` and `vertical_db` are ordered arrays of SPL in dB re 20 µPa. `horizontal_norm_db` and `vertical_norm_db` subtract the on-axis level at that frequency. An off-axis lobe can be louder than the front.
- `horizontal_beamwidth_deg` and `vertical_beamwidth_deg` measure the contiguous arc around the front. Each side uses the first threshold crossing, linearly interpolated in dB. A separate side lobe does not increase this width. A curve that never falls to threshold yields 360°. Infinite-baffle edges clip exactly at ±90°.
- `on_axis_db` is the front level. `front_to_back_db` subtracts the rear level from the front. An infinite baffle imposes zero rear pressure, so its front-to-back ratio is undefined. Use a finite mesh to study cancellation.
- `sound_power_db` is the pressure level of the spherical mean square at the selected radius. `sound_power_w` converts that mean square into radiated acoustic watts by multiplying by 4πr²/(ρc). These two fields have different distance dependence. Doubling a far-field reporting radius drops the level by 6.02 dB and leaves watts unchanged.
- `axial_di_db` equals on-axis minus spherical level. `spdi_db` equals listening window minus spherical level. `erdi_db` equals listening window minus early reflections. A rapid transition around a crossover deserves a look at driver spacing, directivity or filter settings.
- SPL has a −300 dB floor. Ratios involving silent references or a silent rear use JSON null. A silent axis also makes normalized cuts and beamwidths null.

### Acoustic averages

These are estimates for design comparisons. They are inspired by spinorama workflows and do not certify measurement-standard compliance. At each direction the source pressures add with phase. Across directions the averages use squared RMS pressure before conversion to dB.

| Metric or reflection group | Angles averaged with equal weights |
|---|---|
| `listening_window_db` | On axis, horizontal ±10°, ±20°, ±30° and vertical ±10° |
| `front_wall` | On axis, horizontal ±10°, ±20°, ±30° |
| `side_walls` | Horizontal ±40°, ±50°, ±60°, ±70°, ±80° |
| `rear_wall` | Horizontal ±90° and 180° |
| `floor` | Vertical −20°, −30°, −40° |
| `ceiling` | Vertical +40°, +50°, +60° |

`reflections_db` contains the five group levels. `early_reflections_db` gives each group one fifth of the mean-square average. `predicted_in_room_db` combines 12% listening window, 44% early reflections and 44% spherical power in that same linear domain. This is a relative spectral estimate. Room dimensions, boundaries, reverberation time, furniture and listening position are absent. Do not use the estimate to tune narrow bass corrections.

### Spatial integration and convergence

For generated fields, Acusim samples the sphere using Gauss–Legendre integration in the forward direction cosine and uniform bearings around +z. Order N uses N polar nodes with 2N bearings each, plus a separate grid at N/2. Even orders avoid samples on the infinite-baffle discontinuity. A single BEM factorization per frequency serves both grids and both cuts. The separate `two_plane_db` field uses only the horizontal and vertical cuts.

`power_delta_db` reports absolute disagreement with the coarser integral. The result includes `max_power_delta_db` and flags disagreement over 0.25 dB. Recheck with larger `sphere_order`, smaller `step_deg` and a finer acoustic mesh. Even two grids with excellent agreement can miss a narrow lobe. The cut count times the frequency count is limited to 500,000, in addition to the [acoustic cache limits](design.md).

### Imported measurements and operators

A fixed `boundary` has only the field rows supplied by its author. Map each signed angular cut via the two probe lists in `angles_deg` order, including both endpoints. At 5° spacing each list has 73 IDs. Reuse shared IDs for the front and back and only duplicate other positions when justified by symmetry. Do not fill missing directions with guessed levels.

The returned `power_method` is `two_plane`. Each polar ring, from one half-step before to one half-step after its centre, has weight (cos θ₁ − cos θ₂)/2 with the polar caps clamped to 0° and 180°. Each ring averages its four bearings from the two cuts. The coarser estimate keeps every second angle. Unsampled diagonal lobes may change the result. For finite-range probes leave `probe_distance_m` unset. Watts remain null and all spatial averages are finite-range proxies.

## Lumi VII

The small [regression design](../studies/lumi/check.acusim.json) lacks complete cuts. The [archive adapter](../studies/polar/lumi_polar.py) rebuilds them at either of the two supplied radii. It also reports `far_front_to_back_db` from the archive's horizontal far-field operator. There is no matching far-field vertical operator.

```sh
export PYTHONPATH="$PWD/python" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export LUMI=/path/to/Lumi-VII.zip
python studies/polar/lumi_polar.py "$LUMI" build/lumi-2m.json --trial
python studies/polar/lumi_polar.py "$LUMI" build/lumi-1m.json --distance 1 --trial
python studies/polar/lumi_polar.py "$LUMI" build/lumi-job.json --mesh check --job
build/acusim polar build/lumi-job.json > build/lumi-check.json
```

Omit `--trial` for the original preset. `--job` writes replay input for the native command. The direct script adds the far-field comparison after running the native polar analysis.

| Trial A | Front minus rear at 1 m | At 2 m | Far field | 2 m horizontal / vertical −6 dB coverage |
|---|---:|---:|---:|---:|
| 30 Hz | 0.54 dB | 0.35 dB | 0.45 dB | 360° / 360° |
| 220 Hz | 15.25 dB | 12.77 dB | 10.26 dB | 190° / 186° |
| 250 Hz | 24.55 dB | 27.17 dB | 22.79 dB | 174° / 173° |
| 315 Hz | 16.25 dB | 17.35 dB | 19.44 dB | 171° / 190° |
| 500 Hz | 15.45 dB | 16.24 dB | 15.32 dB | 174° / 214° |
| 630 Hz | 13.96 dB | 14.00 dB | 14.61 dB | 188° / 221° |
| 1 kHz | 8.81 dB | 8.60 dB | 7.01 dB | 228° / 200° |

These are simulated values. Compare prototype data at the same distance from the head centre. At 30 Hz a downward point on the 1 m ring comes close to the vent and rises about 17 dB above the front. Its contribution heavily biases the spatial proxy. The original model also omits the plinth and room. Keep near-vent checks separate from far-field directivity.

## Tests and timing

`tests/test_polar.py` compares integrated watts with the analytical resistance of a baffled circular piston. It also checks beamwidth from a Bessel series, dipole and monopole limits, radius scaling, angular convergence, room weights, BEM field orientation, passive crossover projections, invalid inputs and silence.

```sh
PYTHONPATH=python OPENBLAS_NUM_THREADS=1 python studies/polar/benchmark.py
```

The [benchmark](../studies/polar/benchmark.py) times end-to-end Python calls using 502 matching directions. The reference runs four separate `simulate` sweeps for the two cuts and the two sphere grids. NumPy independently constructs the quadrature. Warming and accuracy checks happen outside the timed interval. A sample Linux x86-64 run used five alternating trials and one solver thread.

| Design | Frequencies | Combined median | Separate median | Ratio |
|---|---:|---:|---:|---:|
| two_way | 121 | 20.52 ms | 195.07 ms | 9.50× |
| cardioid | 11 | 221.12 ms | 475.58 ms | 2.15× |

Largest disagreement across cut levels, integrated power and convergence deltas was under 5×10⁻¹⁴ dB. The comparison includes JSON encoding, binding and decoding. The separate calls return more data and leave aggregation outside their timing. These measurements describe the whole workflow. They do not isolate solver speed or compare against another package.

## References

[Spinorama](https://measurements.spinorama.org/docs/04_library.html) and [VituixCAD](https://kimmosaunisto.net/Software/VituixCAD/VituixCAD_help_20.html) illustrate directivity workflows. [Audiomatica AN-022, page 2](https://www.audiomatica.com/wp/wp-content/uploads/APPNOTE-022.pdf#page=2) lists the angular groups. The [AutoEQ Rust implementation](https://docs.rs/autoeq-cea2034/latest/src/autoeq_cea2034/lib.rs.html) documents group energy and predicted-room weights. Acusim uses independent numerical routines, with spherical integration available for generated fields.
