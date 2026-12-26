# Design and result contract

The CLI reads one UTF-8 JSON object. The Python API takes the same object as a dict. `acusim schema` exports the structural JSON Schema. `acusim validate FILE` checks that schema, IDs, references, ranges, drive and taper rules, static topology and optional mesh. A frequency-dependent singularity can still appear during simulation. Unknown fields and duplicate JSON keys are errors.

## Minimum model

```json
{
  "nodes": {"rear": 5, "cone": 0},
  "drivers": {
    "bass": {
      "front": "cone", "back": "rear", "sd_cm2": 80,
      "mmd_g": 12, "cms_mm_N": 0.8, "rms_Ns_m": 1.1,
      "bl_Tm": 6.5, "re_ohm": 5.8, "le_mH": 0.4
    }
  },
  "outlets": {"cone": {"area_cm2": 80}},
  "hz": [50, 80, 120]
}
```

`nodes` maps IDs to net litres. A positive volume is a uniform-pressure, adiabatic air compliance. Zero is a junction. Air above and below a piston belongs to different nodes. A sealed rear needs positive volume. A zero-volume node at a closed duct end imposes zero net flow. Any number of components can meet at a junction. Optional `leaks` maps node IDs to nonnegative shunt conductance in m³/(s Pa). A leak dissipates energy and contributes no external field.

IDs use letters, digits, underscores and hyphens. The model accepts 2–64 nodes and up to 256 total drivers, ducts and outlets. At least one active driver and one outlet are required. Optional `name` and `notes` are free text.

### Drivers and passive radiators

Each named driver injects volume flow at `front` and withdraws it at `back` for positive motion. Signed RMS voltage sets polarity. Use a distinct front junction and outlet for a direct piston. Place both terminals at internal duct junctions for a tapped horn. Several drivers can share a chamber. They each have their own ideal voltage source.

| Key | Units | Meaning |
|---|---|---|
| `sd_cm2` | cm² | Effective piston area |
| `mmd_g` | g | Dry moving mass, excluding acoustic loading |
| `cms_mm_N` | mm/N | Mechanical compliance |
| `rms_Ns_m` | N s/m | Mechanical resistance |
| `bl_Tm` | T m | Force factor, zero selects a passive radiator |
| `re_ohm` | Ω | Coil resistance, required when active |
| `le_mH` | mH | Series inductance, default 0 |
| `volts` | V RMS | Signed source before filters, default 2.83 |
| `delay_ms` | ms | Nonnegative delay, default 0 |
| `filter` | | `none`, `lowpass2`, `highpass2`, `lowpass4` or `highpass4` |
| `cutoff_hz` | Hz | Required only when filtered |
| `xmax_mm` | mm | Optional one-way peak travel limit for this driver |

A passive radiator takes the five mechanical and motor fields through `bl_Tm`, the two node IDs and optional `xmax_mm`. Omit electrical parameters. Filters are analog Butterworth second-order or Linkwitz–Riley fourth-order transfer functions. Imported T/S data often use loaded Mms. Use the [builder](builders.md) to remove a documented air-mass estimate.

### Ducts and outlets

Each optional `ducts` entry has `from` and `to` node IDs, `length_mm` and upstream `area_cm2`. Choose `shape` from `cylinder` (default), `conical` or `exponential`. Only tapered ducts require and accept `end_cm2`. Conical sections interpolate radius linearly. Exponential sections interpolate area logarithmically. `loss_Np_m` is nonnegative amplitude attenuation in nepers/metre, default zero. Orient sections along the path and connect branches by shared node IDs. Include internal end corrections in length. The outlet already loads the radiating end.

Each key in `outlets` names an existing node. Give it `area_cm2` and optional `xyz_mm` relative to the origin. In the analytic model each outlet is a baffled piston facing +z. Position changes relative phase. Fields add coherently and vanish behind the baffle. In the [BEM model](bem.md), mesh patches determine the radiating areas, positions, orientations and all mutual loads. Omit offsets in this mode. Keep aperture area consistent with the final duct or driver. The solver preserves volume flow when areas differ.

### Sweep and coordinates

- `air` optionally sets `rho` in kg/m³ and `c` in m/s. Defaults are 1.204 and 343.
- Use strictly increasing positive `hz` samples or `sweep` with `start_hz`, `stop_hz` and `points`. The default sweep is 121 log-spaced points from 20 to 500 Hz inclusive. An explicit grid may contain one frequency.
- `angles_deg` is a list of [azimuth, elevation] pairs. The default is [[0,0]]. Azimuth rotates from +z toward +x. Elevation goes toward +y. Use [180,0] for rear. `distance_m` defaults to 1. Pressure is extrapolated from the far field.
- `threads` defaults to 1, maximum 32. It affects independent radiation frequencies and search batches. Start with one for short sweeps. Large meshes allocate dense complex matrices for each concurrent frequency.
- The grid limits are 16,384 frequencies and 720 angles. Large outputs are capped at 500,000 frequency × (components + nodes + angles) entries. The cached acoustic basis is capped at eight million complex coefficients. Split large sweeps.

## Optimization

```json
{
  "goal": {
    "target_db": 86,
    "max_peak_mm": 4,
    "max_duct_m_s": 14,
    "max_w": 12,
    "max_litres": 12,
    "vary": {
      "nodes.box": [4, 12],
      "ducts.vent.length_mm": [60, 320],
      "drivers.woofer.volts": [2, 6]
    },
    "budget": 512,
    "seed": 0
  }
}
```

This fragment fits the [reflex template](../examples/reflex.json). Bounds are inclusive and must contain the initial value. An explicit numeric value must already exist for each varied field. Up to 16 paths can vary independently.

- `nodes.ID` changes net volume in litres.
- `ducts.ID.FIELD` accepts `length_mm`, `area_cm2`, `end_cm2` for tapers, or `loss_Np_m`.
- `drivers.ID.FIELD` accepts `volts`, `delay_ms`, `cutoff_hz`, `mmd_g`, `cms_mm_N` or `rms_Ns_m`.

Changing a duct area does not change outlet area. For a flush mouth whose outlet and duct must track each other, vary them together in an outer Python loop. Changing driver mechanical data is useful for passive mass or sensitivity studies. Do not silently change a manufacturer's specifications to improve a result.

Set `target_db` for a constant SPL target, default 85 dB. Alternatively, supply `curve` as increasing [Hz, dB] pairs. Levels interpolate in log frequency and clamp to the endpoints. Every frequency receives equal weight. `angle_offsets_db` adds one desired dB offset per scored direction in the order of `angles_deg`. It defaults to [0], scoring the first probe. For example, [0,-16,-6] with probes [[0,0],[180,0],[90,0]] requests the target at the front, 16 dB below it at the rear and 6 dB below it at the side. Extra probes still appear in the results.

The primary objective minimizes the largest positive fractional excess over any specified limit. Among equally feasible candidates, the search minimizes RMS dB error across scored directions and frequencies. The initial design counts toward `budget` (default 128). Global Halton samples and local coordinate and multivariate trials run in deterministic batches of 16. The seed offsets the sequence. A partial nonnegative squared error and running maximum excess bound the final score. Losing candidates can stop early. The search is heuristic, with no global optimality guarantee.

- `max_peak_mm` applies to all diaphragms, including passive radiators. Individual `xmax_mm` limits also apply.
- `max_duct_m_s` checks peak particle velocity at both ends of each duct. Subdivide long sections to check internal antinodes.
- `max_w` checks maximum total real electrical input at a single frequency, summed across driven coils. Check individual channels, peak voltage, current and heat separately.
- `max_litres` includes net chamber volume and integrated duct air volume. Wall material, packaging, driver displacement and clearances are additional. Effective end corrections in a duct length also affect this estimate.
- All optional limits default to unlimited. A feasible result only certifies the specified sampled bounds. Narrow peaks and dangerous out-of-band behavior can be missed.

## Read the result

Every complex number is [real, imaginary] using RMS phasors and exp(+jωt). `simulate` returns metadata, warnings, a summary and one row per frequency in `samples`. `--summary` omits rows. The CSV has one row per frequency and angle. For null pressure a −300 dB floor keeps metrics finite.

| Field in a sample | Meaning |
|---|---|
| `fields[i].pa`, `fields[i].spl_db` | Complex pressure and level relative to 20 µPa at probe i |
| `drivers.ID.velocity_m_s`, `peak_mm` | Complex diaphragm speed and one-way peak displacement |
| `drivers.ID.current_a`, `z_ohm`, `watts` | Active coil current, terminal voltage/current and real input. Impedance is null for negligible current and includes other active excitations |
| `ducts.ID.in_m3_s`, `out_m3_s`, `peak_m_s` | Downstream-oriented endpoint flows and highest endpoint peak speed |
| `nodes_pa`, `outlets_m3_s` | Node pressure and radiated volume flow by ID |

`min_db` and `max_db` describe the first probe. `rmse_db` uses all scored probes. `pivoted_solves` counts calls to the augmented solver. BEM loads always use that path. `reference` forces it for analytical outlets. Both solvers share the component kernels.

`optimize` returns `initial`, `best`, `values`, a complete replayable `design` and `search` statistics. The best summary comes from recompiling and checking that design with the augmented equations. This replay reuses the exterior basis. `scored_frequencies` counts search samples for successful or pruned trials, excluding rejected solves, drive preparation and final replay. A rejected trial encountered a numerical error. Investigate frequent rejections before relying on the result.
