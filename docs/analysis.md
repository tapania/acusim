# Response, electrical headroom and tolerances

Use `analyze` when you need to locate a problem on the frequency axis. Use `tolerance` before committing a design to CAD or buying nominal components.

```sh
build/acusim analyze @reflex
build/acusim job analyze | build/acusim analyze -
build/acusim job tolerance | build/acusim tolerance - > build/ranges.json
```

```python
import acusim as ac
d = ac.job("tolerance")["design"]
r = ac.analyze(d, reference_db=85)
print(r["corners"]["f3"], r["sweep_limit"])
t = ac.tolerance(d, {"nodes.box":[4.65,5.35], "drivers.woofer.re_ohm":[5.4,6.6]},
                 samples=128, seed=1701)
print(t["sensitivity"][0], t["passed"])
print(ac.simulate(t["worst_design"], summary=True, reference=True)["summary"])
```

## Response

CLI input is a design or `{"design": ..., "probe": 0, "reference_db": 85}` with optional fields below. The Python keywords have the same names.

- `probe` is a zero-based field index or a named probe ID. Scoring in `summary` retains the design's original target and probe ordering. The additional metrics use the selected probe.
- `reference_db` defaults to the arithmetic average of sampled dB values inside the goal band, or the full sweep when no band is set. Use a known passband reference if the sweep contains long stopbands. Equal sample weighting makes the default grid-dependent.
- `unwrap_delay_ms` is the coarse delay removed before unwrapping and added back to the reported phase. The default is the propagation time for generated far-field probes, zero for imported loads and finite points. Include known electronic delay on sparse grids. `largest_phase_steps_hz` flags adjacent residual steps above 144°. Aliasing by a whole turn can be invisible. Refine the frequency grid, especially at deep nulls.
- `crossover` accepts [fixed passive circuit options](crossover.md) with the design supplied separately. To use a discrete winner, get `job = result["search"]["job"]` and call `ac.analyze(job.pop("design"), crossover=job)`.

`corners.f3`, `f6` and `f10` report every threshold crossing with direction over the full sweep, interpolating level linearly in log frequency. The lower and upper pair bounds the connected region around the highest sample in the goal band. Missing bounds remain null. Sample rows return wrapped and unwrapped phase and the derivative −dφ/dω in milliseconds using three points on the actual, possibly nonuniform grid. The two endpoints lack a centred derivative. Phase is suppressed below or at −180 dB SPL, where roundoff at blocked ports or exact cancellations can overwhelm the result. Inspect nulls on either side before interpreting negative delay.

The example with the additional LR-2 branch has an estimated 67.42 Hz lower −3 dB crossing referred to 85 dB. The first active limit is woofer excursion at **42 Hz**, outside the 65–200 Hz goal band. Its margin is 6.11 dB. `analyze` and `diagnose` both check the entire original sweep.

### Electrical load and attainable SPL

Per-motor fields include RMS voltage and current, apparent power, real input power, copper dissipation I²Re and impedance magnitude and phase. A coil's apparent V/I can reflect concurrent drive on other channels. For a one-port test, hold the other voltage sources at zero with [ZMA export](measure.md). The optional series LR-2 branch models frequency-dependent motor losses. Supply positive `l2_mH` and `r2_ohm` together. The blocked electrical impedance is

```text
Re + s Le + R2 (s L2) / (R2 + s L2)       s = j 2πf
```

In this equation inductances are in henries. The shunted inductor adds no DC resistance. Copper loss excludes dissipation in R2. [Klippel's impedance comparison](https://www.klippel.de/fileadmin/klippel/Files/Know_How/Literature/Papers/Voice_Coil_%20Impedance_04.pdf) gives the circuit convention.

For each tone, scale all source amplitudes together. The available gain is the smallest of 20 log10(limit/actual) for displacement, duct speed, RMS current and RMS voltage, and 10 log10(limit/actual) for real watts. Passive results include part dissipation limits and source current. `linear_limit_spl_db` is the selected SPL plus that gain. `sweep_limit` is the tightest sampled bound across the entire sweep. Negative margins indicate overload. With no applicable limit, the result stays null. Size and minimum impedance constraints cannot be repaired by gain changes and remain separate in `summary`. An unlisted power rating, DSP clipping, distortion, heating, dynamic compression or vent noise can dominate well before a linear ceiling. The ceiling applies to one tone at a time.

## Tolerances

Supply a job with `design`, `ranges`, optional `samples` (2–10,000, default 128) and `seed` (0–1,000,000). Keys are [search parameter paths](design.md#optimization) plus `drivers.ID.re_ohm`, `drivers.ID.le_mH` and positive `drivers.ID.bl_Tm`. Bounds are absolute, increasing, contain the initial value and use JSON units. Use up to 16 ranges. The job replaces any optimizer ranges for the duration of this experiment.

The native solver prepares one acoustic basis and reuses the topology for all variants. It evaluates nominal, both endpoints of each parameter independently, then an independently shuffled Latin hypercube with one uniform draw per stratum per parameter. The seeded sequence is independent of worker count. Parallelism follows `design.threads`. Sweeps including endpoints may use at most four million frequency samples.

- `sensitivity` ranks parameters by the largest absolute difference between their two endpoint SPL traces inside the goal band. Both endpoint summaries are included.
- `trials` preserves every combined sample, applied values and summary. `passed` counts combined samples satisfying the explicit physical limits. No probability distribution has been measured.
- `envelope` contains first-probe SPL min, interpolated 5th, 50th and 95th percentiles and max at each frequency over combined samples. The nominal curve is separate.
- `worst_index` identifies the combined sample with largest constraint excess, then largest dB error. `worst_design` removes the old optimization ranges so that it can be replayed independently.

The sample job finds the largest individual effect for chamber volume, about 2.47 dB near 81 Hz. The result is specific to these ranges. Varying duct area alone does not move its external aperture. Keep correlated variations, such as a duct changing the volume of the chamber it displaces, in a physical generator. Use [the Lumi study](../studies/lumi/README.md) for such a case. Never vary a dimension in isolation if it also changes a frozen boundary operator.
