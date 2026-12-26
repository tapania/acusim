# From T/S data to a cabinet and simulation

`python -m acusim.box` sizes an ideal one-woofer sealed or vented box. The command returns a complete Acusim design, an independent acoustic alignment estimate, outside dimensions, a six-panel cut list and warnings. Review the report before piping just the acoustic design into Acusim.

Save this as `box.json`. All driver numbers are illustrative.

```json
{
  "ts": {
    "fs_hz": 45, "qes": 0.44, "qms": 4.2, "vas_l": 20,
    "sd_cm2": 120, "air_mass_g": 1, "re_ohm": 5.8, "le_mH": 0.35
  },
  "cabinet": {
    "material": "plywood", "wall_mm": 18, "width_mm": 240, "height_mm": 400,
    "displacement_l": 1.2
  },
  "vented": {
    "net_l": 24, "fb_hz": 45, "count": 2, "diameter_mm": 44,
    "tube_wall_mm": 2, "end_correction_mm": 32
  }
}
```

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
python -m acusim.box box.json
python -m acusim.box box.json --design-only | build/acusim diagnose -
```

In Python, use `from acusim.box import design_box` then `design_box(spec)` with the same dictionary. You can use the entire `ts` object from [a measurement fit](measure.md) after checking its warnings. The driver accepts the [T/S builder fields](builders.md), optional `xmax_mm` and the optional LR-2 pair `l2_mH`, `r2_ohm`. Qts and Mms are derived from the primary parameters. If given separately, they are consistency checks. Set the desired `volts` explicitly when 2.83 V RMS is inappropriate.

## Sealed

Replace the entire `vented` entry with `"sealed": {"qtc": 0.7071067811865476}` to target the maximally flat alignment, or specify `"sealed": {"net_l": 10}` to analyze a known net volume. Qtc must exceed the driver's Qts for a finite positive volume. With a target Qtc of 1/√2, the example gives 9.293 L and Fc = F3 = 79.89 Hz.

The ideal equations give Qts = 1/(1/Qms + 1/Qes), Qtc/Qts = Fc/Fs = √(1 + Vas/Vnet). The half-power point F3 solves x⁴ / ((1−x²)² + (x/Qtc)²) = 1/2 with x = F3/Fc. This estimate neglects inductance, additional losses and frequency-dependent radiation. Check the actual predicted response in the exported model.

## Vented

For N identical round vents of bore area S, the [Helmholtz estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC3231073/) gives effective length NS(c/(2πFb))²/Vnet in SI units. `end_correction_mm` is the explicit **total per port** for the inlet and outlet together. Supply a value consistent with the physical terminations. The baffled low-frequency exterior contribution is 8r/(3π) with bore radius r.

| Example length | Per port | Meaning |
|---|---:|---|
| `effective_mm` | 186.47 mm | Total effective length including both ends |
| `physical_mm` | 154.47 mm | Physical length from the outside face, including baffle thickness |
| `duct_mm` | 167.80 mm | Solver length including only the inner correction |

Acusim's piston model already loads the exterior mouth. Counting its end correction twice would lower tuning. The example predicts minimum cone speed near 44.8 Hz on a 0.05 Hz grid. The network models distributed duct propagation. Adjacent vents, nearby surfaces, flares and high-amplitude flow can shift the real tuning. The simple model omits mutual radiation loading between outlets. Verify with impedance and cone-motion measurements.

## Panels and air volume

Supply external width and height in mm. Enter `displacement_l` for driver basket, bracing, electronics and other **non-port** objects inside the box. Port displacement uses each tube's outer area times the length behind the front panel. Set `tube_wall_mm` for real tubes. Its default of zero treats the wall as negligibly thin. The example adds 0.494 L for the two tubes to give 25.694 L gross internal volume and an outside depth of 382.02 mm.

The front and back span the entire width and height. Both sides fit between them. The top and bottom fit between the sides, front and back. The stock thickness applies to all six panels. Dimensions are unrounded, with no saw kerf, rebates or finishing allowance. Model outlet coordinates are relative to the centre of the front panel. The effective piston and a single row of straight tubes must fit on the inner baffle rectangle. A gap smaller than one bore diameter at the rear triggers a warning. Independently check the full driver flange, cutouts, basket depth, inlet clearances, fasteners, structural loads and braces before construction. The panel geometry is for packaging. Radiation uses an infinite baffle.

The workflow draws on [QSpeakers](https://github.com/be1/qspeakers), [Scimpy](https://github.com/maqifrnswa/scimpy) and [speakarbuilder](https://github.com/David12752/speakarbuilder). See also [Purdue loudspeaker notes](https://engineering.purdue.edu/ece103/LectureNotes/SRS_Loudspeaker_Parameters.pdf) for closed-box relationships.
