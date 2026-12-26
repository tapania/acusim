# External horn checks

From the repository root, build the bindings and reproduce the comparisons offline with Python 3.10+.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
python3 studies/horn/replicate.py --out build/horns
python3 studies/horn/coverage.py --out build/horns
build/acusim polar build/horns/selected.json > build/horns/polar.json
```

`replicate.py` writes three editable fixtures, `comparison.csv` and `metrics.json`. Embedded motors provide nonzero drive only. The comparison divides out driver response. The executable model and units are described in [horn physics](../../docs/horn.md).

## Measured exponential and tractrix horns

John T. Post and Elmer L. Hixson, [A Modeling and Measurement Study of Acoustic Horns](https://audioroundtable.com/misc/post_hixson_horns.pdf), University of Texas at Austin, May 1994, chapter 4. Both nominal horns have throat radius 25.4 mm, mouth radius 271 mm and length 559 mm. The experiment approximated an infinite baffle. The authors report manufacturing deviations, especially on the tractrix, and discuss wall vibration. We use nominal dimensions without adjusting for the measured curves. The far fields were reconstructed from near-field measurements. Each ka is based on the **mouth** radius. We set c = 343 m/s to convert to Hz.

The CSV files are sparse estimates read from the blue measurement curves, separate from the computed markers. They are rounded to 0.1 dB or 0.01 normalized impedance. Precision of the plotted traces, sampling near peaks and digitization limit this comparison. The numbers are neither raw microphone records nor uncertainty intervals.

| File | Source figures | Samples |
|---|---|---|
| post_load.csv | 4.26–4.29 | Normalized resistance and reactance at ka = 1 to 9.5 in 0.25 steps |
| post_axis.csv | 4.32–4.33 | On-axis pressure relative to throat pressure on the same grid |
| post_polar.csv | 4.34–4.41 | Average of the two sides at 5° spacing, relative to the axis, ka = 2, 4, 10 and 24 |

The one-mode control is the same finite-element formulation restricted to the constant radial function. This gives Webster propagation with a uniform piston mouth. Higher modes change both the pressure load and the beam. RMS errors below use equal weights per comparison point.

| Quantity | Samples | One mode | 18 modes | 26 modes |
|---|---:|---:|---:|---:|
| Exponential off-axis, dB | 72 | 13.54 | 0.77 | 0.77 |
| Tractrix off-axis, dB | 72 | 14.09 | 0.99 | 0.99 |
| Combined off-axis, dB | 144 | 13.81 | 0.89 | 0.89 |
| Exponential normalized complex Z | 35 | 0.142 | 0.029 | 0.029 |
| Tractrix normalized complex Z | 35 | 0.354 | 0.082 | 0.082 |
| Exponential axial coefficient, dB | 35 | 5.51 | 3.04 | 3.04 |
| Tractrix axial coefficient, dB | 35 | 5.92 | 2.76 | 2.76 |
| Exponential axial shape, dB | 34 | 2.11 | 0.46 | 0.46 |
| Tractrix axial shape, dB | 34 | 3.11 | 0.53 | 0.53 |

On-axis normalization removes the 0° points from the polar score. The one-mode prediction has deep piston nulls that dominate the dB error. The largest remaining difference is 3.22 dB on the exponential horn at ka = 24, 40°. Complex impedance errors are absolute RMS magnitudes of differences in z = Z S_throat / (ρc). These values are dimensionless.

**The axial level remains unresolved.** We interpret the far-field coefficient from Eq. 4.24 as 20 log10 |kr p_axis / p_throat| at r = 1 m. It averages 3.01 dB above the exponential and 2.72 dB above the tractrix readings. The plotted level convention could account for some of this difference. There is insufficient evidence to assume a specific conversion. Both raw comparisons are retained. The separate shape test sets measured and predicted values to zero at ka = 4 and omits that reference point. This does not establish absolute loudspeaker sensitivity.

## Independent finite-element simulation

COMSOL Multiphysics 6.3, [Optimizing the Shape of a Horn, application 4353](https://www.comsol.com/model/optimizing-the-shape-of-a-horn-4353), [model instructions](https://www.comsol.com/model/download/1337231/models.aco.horn_shape_optimization.pdf), Figs. 3–4. We took readings from the published original cone curves. No COMSOL license or client is required for this comparison.

The geometry includes a 25 mm long straight feed of radius 25 mm and a cone 175 mm long ending at radius 100 mm in an infinite baffle. We use 1 Pa peak incident plane pressure. With mean throat impedance z, the corresponding RMS input volume flow is √2 S_throat / [ρc(1+z)]. The feed is below first axisymmetric higher-mode cutoff. The Acusim port prescribes uniform velocity, so the two inlet conditions may differ for evanescent components.

| Input readings | Points | One mode RMS | 18 modes RMS | 18 modes max |
|---|---:|---:|---:|---:|
| cone_axis.csv, initial design, 3.5–6.5 kHz at 250 Hz | 13 | 2.50 dB | 0.07 dB | 0.13 dB |
| cone_polar.csv, reference, 5 kHz, 0–90° at 5° | 19 | 5.78 dB | 0.29 dB | 0.74 dB |

Both use finite positions at 1 m from the mouth. The far-field approximation gives 0.85 and 0.62 dB RMS respectively. Readings are approximate. The two published graphs give 69.9 and 70.1 dB at their shared point. Small errors here should be interpreted at plot resolution.

## Refinement and performance

Standard uses 18 radial functions, at least 128 quadratic axial elements and 80 segments per curved profile. Fine uses 26, 240 and 160. Both preserve the cone's exact two straight segments. Refinement changed the 144 off-axis predictions by at most 0.0035 dB and normalized complex loads by less than 0.00036. This is a joint refinement check on these cases. No universal error bound follows.

`make -j4 bench` times a 20-frequency, 91-angle cone against a denser calculation. `make -j4 test` checks the analytical piston impedance, conical and cylindrical transfer matrices, independent finite and far pressure formulas, integrated acoustic power and electrical energy balance. It also checks the digitized benchmark data.

## Example design search

`coverage.py` compares one cone with 80 monotone cubic Bézier flares. Each has 25 mm throat radius, 100 mm mouth radius and length 175 mm. The hypothetical driver and input are fixed. The objective rewards −1.5 dB at 15° and −6 dB at 30°, penalizing levels above −12 dB from 45° outward and on-axis output below 95 dB. Seven training tones span 2.5–5.5 kHz. A new mesh rechecks the winner at 24 intermediate frequencies.

| Held-out simulation | Cone | Selected flare |
|---|---:|---:|
| RMS error at 30° vs −6 dB | 6.32 dB | 1.36 dB |
| Minimum on-axis SPL | 96.11 dB | 92.45 dB |
| Highest relative level at 45–90° | −14.22 dB | −9.57 dB |

The wider beam costs on-axis sensitivity and increases spill. The selected flare misses both soft limits at some frequencies. These are design predictions. The search writes the fixed design to `selected.json` and holdout details to `coverage.json`.
