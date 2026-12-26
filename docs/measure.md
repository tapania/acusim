# Measurement interchange and driver fitting

Use `python -m acusim.measure` to exchange response files, check a prototype against a prediction or fit measured Thiele–Small parameters. Interchange and SPL comparison use only the standard library and Acusim. For the nonlinear fit, install `python -m pip install '.[fit]'` or supply NumPy and SciPy alongside the built extension.

## Interchange

Run these commands from the repository root.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
python -m acusim.measure export @reflex build/on-axis.frd --probe 0
python -m acusim.measure export @reflex build/woofer.zma --driver woofer
python -m acusim.measure read build/woofer.zma > build/woofer.json
python -m acusim.measure write build/woofer.json build/replay.zma
python -m acusim.measure compare @reflex build/on-axis.frd --probe 0
```

- FRD columns are Hz, SPL in dB re 20 µPa, and phase in degrees. SPL must already be calibrated. ZMA has Hz, magnitude in ohms and phase in degrees. A two-column file stays magnitude-only. Complex fitting requires measured phase.
- Read UTF-8 with optional BOM. Use dot decimals and spaces, tabs, commas or semicolons as delimiters. A leading frequency header and comment lines beginning with `*`, `!`, `#`, `//` or `;` are accepted. Use `read --kind frd` or `--kind zma` for .txt files. Values must be finite, frequencies strictly increasing and positive, and each row the same width. Export is headerless tab-separated text. Imported unwrapped phases are preserved.
- JSON uses `kind`, `hz`, either `spl_db` or `ohm`, and optional `phase_deg`. Simulation produces principal phase with the exp(+jωt) convention. Phase at a zero-pressure null has no physical meaning.
- Pressure export includes the design's original excitation and DSP. Select a probe by zero-based index or imported probe ID. ZMA export drives the named coil at 1 V RMS with all filters bypassed and other active terminals held at zero voltage. It includes acoustic loading and coupling. This is the impedance of the simulated assembly.
- `compare` uses [the SPL comparison](design.md#measurement-comparison), retaining the absolute level offset. If the measured excitation is 30 dB below the model, use `--trim-db -30`. Compare magnitude in this step. Inspect phase independently using the same measurement time reference.

## Fit a pair of impedance sweeps

Start with low-level complex free-air impedance and a second measurement of the same stable driver with either a known attached mass or a known net sealed volume. Keep temperature, mounting orientation, calibration and series wiring consistent. Select a band spanning both resonances with at least twelve points per trace, preferably many more. Include both flanks of each peak. Use the actual effective cone area. Supply the free-air mass correction explicitly, as in [the T/S builder](builders.md). Single sweeps cannot independently fix the mechanical scale.

The following reproducible example uses ideal synthetic data.

```sh
python studies/measure/synthetic.py build/zma --lr2
python -m acusim.measure fit build/zma/free.zma build/zma/mass.zma \
  --sd-cm2 120 --air-mass-g 1 --added-mass-g 9 --lr2 > build/fit.json
python -m acusim.measure fit build/zma/free.zma build/zma/box.zma \
  --sd-cm2 120 --air-mass-g 1 --sealed-l 12 --lr2 --box-l 8 --design-only \
  | build/acusim diagnose -
```

The `--sealed-l` fixture and the optional `--box-l` design volume serve different purposes. The result includes `ts`, `diagnostics`, `warnings` and a validated 1 V sealed `design`. The latter defaults to a net volume of Vas and a sweep from 0.25 to 6 times Fs. Import its driver into a target design with the correct front/back node IDs. Specify actual voltage and excursion ratings separately. The `--design-only` shortcut stops on fit warnings. The full result remains available for review.

```python
from acusim.measure import fit_ts, read_trace, simulate_trace, write_trace

result = fit_ts(read_trace("build/zma/free.zma"), read_trace("build/zma/mass.zma"),
                sd_cm2=120, air_mass_g=1, added_mass_g=9, band_hz=(10, 2000), lr2=True)
print(result["ts"], result["diagnostics"], result["warnings"])
write_trace("build/fitted-box.zma", simulate_trace(result["design"], driver="woofer"))
```

### Model and uncertainty

The fit shares six unknowns over two frequency grids. The coil contributes Re + s Le, with s = j2πf. The optional `--lr2` adds R2 in parallel with L2, in series with the first coil model. For x = f/Fs, the motional impedance is

```text
Rp / (1 + j Qms (a x − b / x))
```

Free air uses a = b = 1. Added mass raises a by Madd/Mms. The sealed air spring raises b by Vas/Vbox. The fit solves the shift jointly with Re, Le, Rp, Qms and Fs. Qes = Qms Re/Rp. The mechanical conversion uses the known load, then the native builder subtracts the specified air mass from Mms. The sealed fixture assumes unchanged driver air load, negligible leaks and no additional damping. Ignore higher modes only within a suitable piston band.

Both sweeps have equal nominal weight. The solver uses analytical derivatives and a broad then narrow robust loss on relative complex errors. The diagnostics retain untrimmed RMS and worst errors for each trace. A large scaled Jacobian condition number suggests weak sensitivity. Check load calibration, shift and frequency coverage even for apparently good fits. The 2% residual and 5% shift warning thresholds are heuristics. Neither the residuals nor conditioning estimates include systematic fixture uncertainty. Repeat measurements with an independent load to assess repeatability.

For the generated 241-point LR-2 sweeps with 9 g added mass, a series-coil fit gave 15.72% free-air relative RMS error. Enabling LR-2 reduced this to below 0.000001% and recovered 18 g Mms, 43.31649 Hz Fs, 1.4 mH L2 and 3.2 Ω R2. The independent 12 L fixture checks the resulting native driver with a zero front radiation load, matching its synthetic assumptions. Tests also cover different sweep grids, 80 seeded motors, noisy magnitudes, phase noise and isolated outliers. These synthetic checks demonstrate algorithmic recovery only.

### Frequency-dependent driver

The C++ solver can use the [Speakerbench manual's published impedance model](https://speakerbench.com/manual/). These optional terms are available through both JSON interfaces. For s = j2πf, use SI units inside the equations.

- Supply `creep_beta` and `creep_hz` to replace the constant compliance with C(s) = C0 [1 + β ln(1 + 2π fcorner / s)]. The mechanical loss field is R0. The spring contributes 1/(s C(s)) to mechanical impedance. This captures frequency-dependent suspension behaviour in the small-signal model.
- With `ke_ohm_sqrt_s`, the additional impedance in series with Re + s Le is the parallel combination of R2, s L2 and Ke √s. The complex square root uses the positive real branch. Without Ke the original LR-2 branch is unchanged.

Example for the [SEAS reference](https://speakerbench.com/manual/data/ADV_L16RNX.json), with the manual's corner of 1.5 times the published Fs. The mapped series inductance is LEB and the shunted inductance is LE. The free-air fixture keeps Mms and releases both acoustic faces.

```json
{
  "front": "front", "back": "rear", "sd_cm2": 104, "mmd_g": 14.8959,
  "cms_mm_N": 0.7849, "rms_Ns_m": 1.714, "creep_beta": 0.1034, "creep_hz": 67.4775,
  "re_ohm": 5.7212, "le_mH": 0.1258, "l2_mH": 1.1774,
  "r2_ohm": 562.405, "ke_ohm_sqrt_s": 0.0386, "bl_Tm": 7.0089, "volts": 0.242
}
```

For a radiating model first account for air mass. The [replication study](../studies/replication/README.md) includes an experimental two-sweep SciPy fit. `acusim.measure fit` continues to use the simpler series-coil or LR-2 method.

## Sources and scope

[Scimpy](https://github.com/maqifrnswa/scimpy) illustrates the ZMA-to-driver workflow. [REW's T/S manual](https://roomeqwizard.com/help/help/html/thielesmall.html) describes the known-load methods and fixture considerations. [VituixCAD help](https://kimmosaunisto.net/Software/VituixCAD/VituixCAD_help_30.html) describes the interchange formats. Acusim implements its own joint fit. Acquisition hardware, the proprietary dual-mass fit and nonlinear distortion are outside this workflow.
