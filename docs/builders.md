# Python builders

[Implementation](../python/acusim/design.py) · [Runnable examples](../scripts/builders.py) · [Tests](../tests/test_design.py)

Run `PYTHONPATH=python python scripts/builders.py`. The functions return editable designs for both the CLI and bindings.

- `ts_driver` converts [T/S data](https://reynal.etis-lab.fr/docs/amea/Philips_Conference_loudspeaker.pdf). Subtract the measured air mass when available. `piston_mass_g` estimates one baffled face.
- `add_line` uses xyz path lengths in mm and areas in cm². Attach taps by returned node ID. Check bends and fit separately.
- `add_cabinet` patches use (face, u, v, width, height) in grid cells. Axes u/v are x/y on ±z, y/z on ±x and z/x on ±y.
- `horn_profile` takes [radii](horn.md). `horn3d_profile` takes [full dimensions](horn3d.md).
