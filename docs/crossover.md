# Passive crossovers

`crossover` solves a passive network against the complex electrical load of every motor in its actual enclosure. It supports shunts, series drivers, ladders, L-pads, Zobel networks and traps. The [example monitor](../studies/crossover/two_way.json) pairs two second-order electrical sections with a tweeter pad. All drivers, component losses and limits in this example are illustrative.

```sh
make -j4 all python
build/acusim crossover studies/crossover/two_way.json > build/crossover-report.json
PYTHONPATH=python python studies/crossover/benchmark.py
```

## Smallest useful job

```python
import acusim as ac

job = {
    "design": ac.example("sealed"),
    "source_v_rms": 2.83,
    "source_ohm": 0.08,
    "connections": {"woofer": ["bass", "0"]},
    "parts": {"L1": {"from": "in", "to": "bass", "l_mH": 0.68, "r_ohm": 0.18}}
}
result = ac.crossover(job)
print(result["summary"]["min_ohm"], result["summary"]["part_max_w"])
```

The same JSON works on stdin using `build/acusim crossover -`. Use a normal [design](design.md) inside the job. The crossover command validates the circuit. The usual `validate` command accepts only the nested design.

| Key | Meaning |
|---|---|
| `design` | Complete acoustic design, including the frequency grid, probe locations, driver parameters and limits. |
| `source_v_rms` | Positive open-circuit RMS voltage of one generator. Default 2.83 V. |
| `source_ohm` | Series resistance of amplifier plus cable. Default 0 Ω. |
| `connections` | Every active driver ID maps to an ordered array of positive and negative electrical nodes. Exchange the two to reverse polarity. Omit passive radiators. |
| `parts` | Optional map of part IDs to components. Each has `from` and `to` nodes, plus `r_ohm`, `l_mH` or `c_uF`. Resistance alongside L or C models series loss. Optional `max_w` limits real dissipation in the part. |
| `min_ohm`, `max_a_rms` | Optional minimum magnitude of load impedance at the amplifier terminals and maximum RMS source current. |
| `vary` | Optional discrete component choices, illustrated below. |

The generator drives node `in` relative to `0`. Use the same ID for terminals wired together. Electrical names are separate from acoustic nodes. The entire circuit must connect to both supply nodes, with at least two terminals at each intermediate node. All part and node IDs use letters, digits, underscores or hyphens. Standalone resistors, capacitances and inductances must be positive. Series resistance can be zero. The solver rejects shorts within a single part, dangling nodes, floating islands and numerically singular systems. Limits are 16 active drivers, 64 electrical nodes, 128 components and 500,000 total output groups across the frequency grid.

**The passive network replaces active drive settings.** Existing driver `volts`, delay, analog filters and SOS sections are ignored after design validation. Model polarity through `connections`. The usual per-driver excursion, voltage and current limits remain active. Use acoustic offsets for driver placement.

## Choose components from stock

```python
import json
from pathlib import Path
import acusim as ac

job = json.loads(Path("studies/crossover/two_way.json").read_text())
job["vary"] = {
    "parts.L1.l_mH": [1.2, 1.5, 1.8],
    "parts.C1.c_uF": [18, 22, 27],
    "parts.R1.r_ohm": [1.2, 1.5, 1.8],
}
result = ac.crossover(job)
print(result["search"]["values"], result["summary"]["violations"])
winner = result["search"]["job"]
if result["summary"]["feasible"]:
    Path("build/selected.json").write_text(json.dumps(winner, indent=2))
    fixed = winner.copy()
    design = fixed.pop("design")
    print(ac.analyze(design, crossover=fixed)["sweep_limit"])
    print(ac.polar(design, crossover=fixed)["max_power_delta_db"])
```

Provide at least two distinct, increasing values for each existing component field, including the starting value. The search enumerates the Cartesian product. It minimizes the worst fractional limit violation first, then the nested design's response RMSE. The original wins exact ties. A part's resistance remains fixed unless explicitly varied. Independent combinations of DCR and inductance can be fictitious, so verify the chosen parts against actual stock.

Use the job-level `vary` here. `design.goal.vary` belongs to the separate acoustic optimizer. Search supports up to 4096 combinations and two million frequency/combination pairs, and requires (frequency/combination pairs) × (electrical nodes)³ ≤ 500 million. A singular starting circuit fails the job. Other numerical failures are counted in `search.rejected` and excluded. `search.initial` is the starting design's acoustic summary. `search.job` is a fixed, replayable job suitable for `crossover`. Its complete simulation is already in the result. For `polar` or `analyze` pass the fixed circuit without the nested design as shown above. Both commands require resolved component values.

For this synthetic monitor the 27 combinations select 1.5 mH, 22 µF and 1.8 Ω. The 121-sample on-axis RMSE over 500–8000 Hz falls from 0.222 to 0.171 dB. The peak-to-peak span increases slightly, from 0.544 to 0.577 dB. A separate 1,001-point sweep from 400 to 10,000 Hz gives 0.170 dB in-band RMSE and minimum impedance magnitude 5.60 Ω. Reversing the selected tweeter drops the minimum in-band level from 84.75 to 78.35 dB. The driver models neglect breakup and mutual radiation in this infinite-baffle example. Treat these numbers as solver checks. Measure voltage, impedance, individual branches and off-axis response on a prototype.

## Interpret the results

The usual `samples` include all complex acoustic fields, duct flows, motor velocities, terminal voltages and currents. Phasors are [real, imaginary] RMS values with exp(+jωt).

- `input` reports voltage at `in`, current leaving the generator, load impedance and phase in degrees, load watts, and dissipation in the source resistance. Load impedance excludes source resistance. Impedance is null for negligible current.
- `nodes_v` and `parts` give node voltages, branch voltages and currents in the declared orientation, and real part losses. Input watts equal the sum of driver watts and part losses. The standard `watts` and `goal.max_w` refer to total driver terminal power. Use `input.watts` for the whole passive system.
- `contributions_pa` maps each active driver to complex pressures at each probe. Each term is the response to that solved terminal voltage with all other motor voltages clamped to zero. Under mutual loading it includes induced motion of the other diaphragms. Adding the complex terms gives the pressure in `fields`.
- `energetic_db` sums squared contribution magnitudes, omitting cross terms. Compare it with the coherent SPL to investigate cancellation. Use `polar` for angularly integrated power.
- `summary` adds `min_ohm`, `max_a_rms`, `max_load_w`, each part's `part_max_w`, and the worst instance of every exceeded constraint in `violations`. Limits apply across the complete sweep. The impedance floor uses fractional shortfall. `feasible` applies only to the sampled frequencies and the supplied limits. Current peaks, heating under program material, core saturation and tolerances still need independent checks.

## Implementation and comparison

At each frequency a one-volt solve for each motor supplies a column of the full complex admittance matrix and its matching acoustic response. Modified nodal analysis stamps this dense driver load together with the passive parts. This retains mutual coupling via shared chambers and exterior or imported pressure loads. After solving, the code checks physical current conservation at every node. The same columns reconstruct all acoustic outputs.

During selection the loop visits frequency first. Every candidate reuses the driver columns and source equations at that frequency. With two active drivers and 121 frequencies, `search.unit_drive_solves` is 242 for the whole search. The final replay uses a second set of 242 solves. [The benchmark](../studies/crossover/benchmark.py) verifies the winner against independent Python calls, then times three runs of each approach. Its end-to-end ratio includes JSON encoding, decoding and the cost of generating full reports for all independent trials. [The tests](../tests/test_crossover.py) also check an analytical RLC network, shared chambers, driver polarity, power balance, the Lumi boundary model and an independent search objective from sample pressures.

Design references include [KFilter6](https://github.com/erdies/kfilter6/blob/main/kfilterdoc.cpp) for the phase-sensitive and energetic views, [VituixCAD](https://kimmosaunisto.net/Software/VituixCAD/VituixCAD_help_30.html) for source and component analysis, and [Passive XO Studio](https://github.com/Mekonik/passive-xo-studio) for exploring component choices. Acusim uses its own implementation.
