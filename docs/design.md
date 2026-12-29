# Design contract

Start from [examples](../examples) or [builders](../scripts/builders.py). Use `build/acusim schema` for keys, types and bounds. [Validation](../src/project.cpp) checks references, incompatible models and geometry. [The Python API](../python/acusim/__init__.py) accepts the same JSON-compatible objects.

## Units and connections

- [Nodes](../examples/sealed.json) hold net litres. Zero means a junction. `leaks` adds shunt conductance in m³/(s Pa).
- [Drivers](../include/acusim/model.hpp) inject flow at `front` and withdraw it at `back`. Supply dry `mmd_g`, effective `sd_cm2`, `cms_mm_N`, `rms_Ns_m` and `bl_Tm`. Active coils require `re_ohm`. Zero force factor selects a passive radiator. See [T/S conversion](builders.md) and [losses](measure.md).
- Signed `volts` are RMS before delay and filters. Check excursion as one-way peak mm. [Filter equations](../include/acusim/physics.hpp) use exp(+jωt). Digital SOS rows are [b0, b1, b2, 1, a1, a2] at `fs_hz`.
- [Ducts](../examples/tapped.json) connect `from` to `to` with `length_mm`, `area_cm2` and optional amplitude attenuation `loss_Np_m`. Tapered shapes require `end_cm2`. Include only internal end corrections. See [slit height, resistive sheets and loss curves](studio.md#air-passages).
- Outlet IDs name nodes. Baffled disks face +z. Provide `area_cm2` and optional `xyz_mm`. The default self loads are independent. Set [piston_coupling](../examples/passive.json) to `mutual` for non-overlapping disks in one plane.
- [Cabinets](bem.md), [round horns](horn.md), [3D horns](horn3d.md) and imported boundaries each replace the disk model. Omit outlet offsets with these models.

## Sweeps and fields

Use increasing `hz` or a log `sweep`. Air defaults to 343 m/s and 1.204 kg/m³. `angles_deg` gives [azimuth, elevation] from +z toward +x and +y. `distance_m` scales the extrapolated far field. For finite probes replace both keys with [points_mm](space.md).

`validate` returns the same geometry metadata as a sweep. On triangular meshes `six_elements_hz` is the frequency at which a wavelength spans six longest edges. This is a screening heuristic. Refine the geometry and [check power](polar.md).

## Imported acoustic loads

[Boundary loader](../src/project.cpp) · [Lumi input](../studies/lumi/check.acusim.json) · [Coupling tests](../tests/test_feedback.py)

Each frequency supplies row-major complex arrays `z` (outlets × outlets) and `h` (probes × outlets), in Pa per m³/s. Follow `sources` order and use [real, imaginary] pairs. Recompute the matrices when the acoustic domain, medium or probes change. Verify sign, passivity and normalization independently.

## Optimization

[Bounds](../src/project.cpp) · [Scoring](../src/study.cpp) · [Search](../src/optimize.cpp) · [Example](../examples/reflex.json)

Put existing numeric paths and inclusive bounds in `goal.vary`. Include each starting value. Use `band_hz` to restrict the score and `target_db` or a frequency curve for the first probe. Additional offsets follow probe order. Limits apply over the full sweep. Set them explicitly. The solver prioritizes feasibility over target error.

## Read the result

[Sample fields](../src/study.cpp) · [CSV columns](../src/api.cpp) · [Integration tests](../tests/test_api.py)

`fields` contains complex RMS Pa and dB re 20 µPa. `nodes_pa`, `outlets_m3_s`, `drivers` and `ducts` use component IDs. `diagnose` reports limiting frequencies and margins. `reference` forces the augmented network using the same radiation model.

## Measurement comparison

[compare.py](../python/acusim/compare.py) interpolates predicted dB on log frequency over the shared range. Match distance, drive, axis and environment. Report the signed measured-minus-predicted offset and the shape error separately. See [measurement import](measure.md).
