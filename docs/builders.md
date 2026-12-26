# Build custom designs from Python

These helpers build ordinary JSON-compatible dictionaries. The examples below
are independent and run with the Python bindings installed. Pass the same
objects to `acusim.validate`, `acusim.simulate`, or write them with
`json.dump` for the CLI. The numbers are illustrative, not manufacturer data.

For smooth horn profiles see [horn_profile and a flare search](horn.md).

The [3D horn builder](horn3d.md) creates elliptical or superelliptical lofts and exports the resulting surface for custom designs.

## Fold a tapered line and tap it with a driver

```python
import acusim
from acusim.design import add_line, piston_mass_g, ts_driver

project = {"nodes": {"throat": 0.6}, "outlets": {"mouth": {"area_cm2": 150}}}
path = [(0, 0, 0), (0, 0, 400), (130, 0, 400), (130, 0, 0), (130, 0, -120)]
tap = add_line(project, "fold", "throat", "mouth", path, [75, 90, 90, 100, 150],
               shape="exponential", loss_Np_m=0.08)
woofer = ts_driver(tap[0], tap[3], fs_hz=52, qes=0.44, qms=4.2,
                   vas_l=10.4, re_ohm=5.8, sd_cm2=100, le_mH=0.35,
                   air_mass_g=2*piston_mass_g(100))
project["drivers"] = {"woofer": woofer}
project["sweep"] = {"start_hz": 80, "stop_hz": 160, "points": 81}
project["goal"] = {"vary": {"ducts.fold_3.length_mm": [75, 200],
                            "nodes.throat": [0.2, 2]},
                   "target_db": 92, "max_peak_mm": 4, "budget": 64}
result = acusim.optimize(project)
print(result["values"])
print(acusim.simulate(result["design"], summary=True))
```

Each station has an xyz position in mm and a cross section in cm².
`add_line` inserts a duct per straight run. Equal areas give cylinders,
otherwise the default shape is conical. The builder preserves existing
endpoint volumes and generates zero-volume intermediate nodes. Index the
returned list to attach drivers, side branches or chambers at a fold.
The solver sees the lengths and profiles. Bend scattering, physical fit,
overlap and wall clearance remain unmodeled. After optimizing a length,
update the physical layout to match.

The driver conversion uses standard small-signal [Thiele–Small
relationships](https://reynal.etis-lab.fr/docs/amea/Philips_Conference_loudspeaker.pdf).
In SI units, with ω = 2πFs,

- Cms = Vas / (ρ c² Sd²)
- Mms = 1 / (ω² Cms)
- Rms = ω Mms / Qms
- Bl = √(ω Mms Re / Qes)

Specify `air_mass_g` explicitly. The solver expects dry Mmd, so the builder
subtracts this correction from inferred Mms. Prefer measured Mms minus Mmd
when available. `piston_mass_g(sd_cm2)` estimates the low-frequency air
mass of one baffled face as 8ρa³/3, where a is effective radius. The example
assumes two such faces in the T/S measurement. This is only an estimate,
especially for unbaffled measurements. Pass zero only if the inferred mass
already excludes air loading. Use the same air properties as the project.

## Mount two radiators on opposite sides

```python
import acusim
from acusim.design import add_cabinet, ts_driver

project = {"nodes": {"box": 5, "left": 0, "right": 0}, "hz": [80, 160],
           "angles_deg": [[0, 0], [90, 0], [180, 0]]}
spec = dict(fs_hz=58, qes=0.52, qms=4, vas_l=6, re_ohm=6,
            sd_cm2=100, air_mass_g=1.1)
project["drivers"] = {name: ts_driver(name, "box", **spec)
                      for name in ("left", "right")}
add_cabinet(project, (150, 200, 200), (3, 4, 4),
            {"left": ("-x", 1, 1, 2, 2), "right": ("+x", 1, 1, 2, 2)})
print(acusim.simulate(project, summary=True))
```

`add_cabinet` takes outer dimensions in mm, cell counts along x, y, z
and a patch per outlet node. It sets `bem` and `outlets` and refuses to
overwrite existing definitions. `cabinet_mesh` returns the bare `bem`
object when you already have outlets. Each rectangular patch is
`(face, u_start, v_start, width, height)` in zero-based grid cells.

| Faces | Increasing u | Increasing v |
| --- | --- | --- |
| +z (front), −z | +x | +y |
| +x, −x | +y | +z |
| +y, −y | +z | +x |

Use ASCII signs in face names. The origin is the cabinet center. Indexing
uses increasing world coordinates on both faces. The example radiators
each cover 100 cm². Net box air volume is specified independently in litres.
When refining the mesh, scale the cell counts and all patch indices and
extents together to retain physical dimensions. Compare results on at least
two grids before using the experimental [exterior BEM](bem.md) for a design
decision. The mesh limit is 2,048 triangles.
