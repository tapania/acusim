# Coverage and acoustic power

[Solver](../src/polar.cpp) · [Options](../python/acusim/__init__.py) · [Analytical tests](../tests/test_polar.py) · [Benchmark](../studies/polar/benchmark.py)

Run `build/acusim polar @horn3d` or `ac.polar(d, step_deg=2, sphere_order=24)`. Signed horizontal and vertical cuts share the forward and rear directions. Beamwidth uses the first crossings relative to the axis, 6 dB by default.

- `sound_power_w` integrates far-field intensity. `sound_power_db` reports mean-square pressure as a level at the selected radius.
- `power_delta_db` compares angular integration with half the order. Increase `sphere_order` for narrow lobes.
- `power_error_fraction` is radiated power divided by real boundary work minus one. Check both grid and mesh if it exceeds 5% in magnitude. Imported data and independent multiple disks lack this check.
- `predicted_in_room_db` uses angular averages. [Room paths](space.md) separately model the listener position.
- Imported data need matching signed `horizontal_probes` and `vertical_probes`. Supply `probe_distance_m` only for far-field references. Two cuts can miss diagonal lobes. See [Lumi](../studies/polar/lumi_polar.py).

[Angular group reference](https://www.audiomatica.com/wp/wp-content/uploads/APPNOTE-022.pdf#page=2) · [Directivity study](../studies/horn3d/README.md)
