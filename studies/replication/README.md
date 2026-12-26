# How Acusim compares with published speaker data

Two comparisons use real measurements. The SEAS test predicts an unused impedance sweep. The Dayton test uses published measurement plots and checks how calibration affects the result. WinISD and LTspice provide simulator comparisons. The Satori case is limited to one reported tuning value. No reference simulator runs as part of this study.

## Reproduce the study

Run from a source checkout with Python 3.10+, NumPy, SciPy and Pillow 9.1+. The regular test suite includes offline graph landmarks and an independent complex impedance test. Fetching the full public inputs is optional.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python" OPENBLAS_NUM_THREADS=1
python -m pip install numpy scipy 'Pillow>=9.1'
python studies/replication/replicate.py --fetch
build/acusim simulate build/replication/peerless-passive.acusim.json --csv
build/acusim reference build/replication/dayton-nominal.acusim.json --csv
python -m acusim.measure export build/replication/seas-2-creep.acusim.json build/held.zma --driver woofer
```

[Source URLs and plot frames](sources.py) map the 12 inputs to cache filenames. Supply them in `build/inputs` and omit `--fetch` for offline use. Override the paths with `--inputs` and `--out`. Credit and rights to the underlying data and figures remain with their authors. The repository stores reconstruction code and a few numerical checks.

[replicate.py](replicate.py) produces `results.json`, 16 editable Acusim models, comparison CSVs and a source manifest with SHA-256 of the bytes used locally. It checks currents, velocities and outlet flows against the augmented solver at every frequency of each saved model. A numerical discrepancy above 1e-9 in SI units fails the run. The separate replication checks allow for image resampling and fitting variation. They prevent regressions in this study. They do not set a universal physical accuracy threshold.

## SEAS L16RNX · complex impedance

Jeff Candy and Claus Futtrup provide the [measurement procedure](https://speakerbench.com/doc/measure.html), [three complex sweeps](https://speakerbench.com/manual/data/Z_L16RNX.json), [model equation](https://speakerbench.com/manual/) and [advanced fit](https://speakerbench.com/manual/data/ADV_L16RNX.json). The fixture uses 0.242 V and two known masses. Keep each sweep on its native frequency grid. The heavier sweep has small rounding differences. The effective area of 104 cm² is for conversion only and cancels in the free-air impedance.

Each test trains on the unweighted sweep plus one added mass. Predict the other by changing moving mass alone. The fixture retains air-loaded mass, with a zero pressure boundary on both sides. Ignore the dummy acoustic output. The free-air predictor must be adapted before use with any piston load.

The baseline uses `fit_ts` with LR-2. The extended fit adds semi-inductance and log compliance to model frequency-dependent loss and suspension creep. The corner stays fixed at 1.5 times the baseline unloaded Fs. The study fits ten positive parameters by robust least squares against complex relative residuals. It uses no published fitted parameters for initialization. The `published` columns independently replay the public ADV parameters derived from all three sweeps. See [field mapping](../../docs/measure.md#frequency-dependent-driver).

| Unseen mass | LR-2 error | Extended error | Extended RMS Ω | Phase RMS | Measured / predicted peak |
|---|---:|---:|---:|---:|---:|
| 8.017 g | 3.13% | 1.56% | 0.115 | 0.65° | 36.204 / 36.204 Hz |
| 16.048 g | 3.90% | 1.85% | 0.151 | 0.58° | 30.90 / 30.90 Hz |

The metric is 100 × RMS of the magnitude of (Zpred − Zmeas) / Zmeas across 233 native samples from 10 Hz through 1 kHz. Phase differences wrap to ±180°. Equal peak bins reflect the sampling resolution. The inferred moving masses were 14.91 and 14.90 g versus the published 14.90 g. Replaying the published model gives 1.17%, 2.18% and 2.08% in the same band for 0, 8.017 and 16.048 g respectively. The original advanced fit has a different objective.

| Extended fit range | 8.017 g, ≤1 kHz | 8.017 g, >1 kHz | 16.048 g, ≤1 kHz | 16.048 g, >1 kHz |
|---|---:|---:|---:|---:|
| 10 Hz–1 kHz | 1.56% | 26.27% | 1.85% | 38.83% |
| 10 Hz–20 kHz | 2.91% | 2.32% | 2.94% | 2.49% |

The wideband runs still withhold the complete test sweep. Both reach the 10 kΩ shunt resistance bound. Individual electrical parameters are weakly determined. Use fits within their intended band and check acoustic response separately. This is one transducer under different loads.

## Dayton RS100-4 · one-metre empty transmission line

[Andrea Rubino's model validation](https://transmissionlinespeakers.com/en/articles/model-validation/) gives Clio Pocket driver parameters, a 35.3 cm² MDF line and paired measurements and LTspice figures. We used Figs. 12, 14, 15 and 21. The physical baseline uses 1,000 mm length, a 60 mm tap from the closed end estimated from the photo, assumed 0.02 Np/m amplitude attenuation, 343 m/s and 1.204 kg/m³. Remove the low-frequency mass of one radiating face. Treat the rectangular duct as a one-dimensional uniform line terminated by an equal-area baffled piston. Set 2.83 V RMS and compare the two outlets individually.

Only the second run fits effective length and attenuation. It uses 96 electrical magnitude samples from 30 to 178.2 Hz. The resulting 1,030.75 mm and 0.1242 Np/m absorb multiple uncertainties, including mouth geometry and leakage. The MDF line is still one metre long. The effective length is unsuitable as a cutting dimension.

| Comparison | Nominal | Calibrated |
|---|---:|---:|
| Measured impedance magnitude, 30–180 Hz | 1.46 Ω | 1.08 Ω |
| Measured impedance magnitude, >180–500 Hz, withheld | 0.65 Ω | 0.16 Ω |
| Measured cone shape, 30–500 Hz | 2.53 dB | 0.96 dB |
| Measured mouth shape, 30–500 Hz | 1.64 dB | 1.16 dB |
| LTspice impedance magnitude, 30–500 Hz | 0.64 Ω | 0.59 Ω |
| LTspice cone / mouth SPL, 30–500 Hz | 2.06 / 1.33 dB | 0.95 / 1.28 dB |
| LTspice cone displacement, 30–500 Hz | 0.272 mm | 0.158 mm |

Errors are RMS on a 601-point log grid or its indicated subset. CLIO labels the near-field microphone plots **UNCAL**. Compare their shapes after removing one mean dB difference per curve. Acusim uses the 1 m half-space magnitude ρf|U|/r for each outlet. The calibrated cone and mouth differences averaged +0.36 and +0.04 dB before removal. Absolute microphone sensitivity and the combined far field remain untested. Convert Acusim peak excursion to RMS for Fig. 21.

The first two measured impedance peaks are about 58 and 120 Hz. The calibrated prediction is 53 and 122 Hz, with the second peak about 2.1 Ω too low. The higher measured peaks near 252 and 411 Hz compare with 257 and 413 Hz. One uniform loss coefficient leaves visible errors even in the fitted range.

## Peerless 830983 · sealed and passive radiator

[Stéphane Dedieu's notebook and WinISD comparison](https://github.com/DrStef/Electroacoustics/blob/870129f2bb4fd76b697ae3bc3a1d13a20f1f78e6/Aspects_of_Electro-Acoustics_SpeakerSimulation_PassiveRadiator_v003.ipynb) describe a 500 cm³ enclosure with an optional Peerless 830878. We read the published WinISD screenshots. The original WinISD project was unavailable. The red series is the passive system and the blue series is sealed.

Use 2 V RMS, nominally 1 W into 4 Ω, 1 m on axis, half space, no coil inductance. Use the source's volume, driver area, Vas, Fs and Qms for each suspension, and its Bl and Re for the motor. Remove one external face mass from each Mms. Use QL 20 referenced to the sealed resonance and no extra absorption. No level shift or curve fitting was applied.

| RMS differences, 481 log samples from 20–200 Hz | SPL | Cone peak travel | Radiator peak travel |
|---|---:|---:|---:|
| Passive | 0.24 dB | 0.020 mm | 0.012 mm |
| Sealed | 0.70 dB | 0.037 mm | — |

The passive radiator peak is about 1.09 mm at 71 Hz versus 1.13 mm near 71 Hz. Both models put the cone travel minimum near 83 Hz. Agreement with a simulator does not establish real output or displacement limits.

## Satori MW16P-8 pair · port tuning

[Martin J. King's Satori MTM report](https://www.quarter-wave.com/Project11/Satori_MTM_Bass_Reflex_Speaker_System.pdf#page=5), pp. 3–5, describes the raw parallel pair with tuning around 35 Hz. We use the reported average Mms, Cms, Re, Lvc, Bl and Sd and infer mechanical damping from Fs and Qms. Model the internal 7.625 × 21.75 × 13.125 inch cavity, subtract a 6.5 inch port of 1.3 inch radius and assume another 1.5 L displaced. Use a 0.61 radius inlet correction and the native radiation load outside.

The simulated minimum of parallel impedance between bass peaks is **37.65 Hz** on a 0.05 Hz grid. Varying the additional displacement between 0 and 3 L and inlet correction between 0.4 and 0.85 radii gives 36.25–39.15 Hz. This misses the stated approximate value. Actual displaced volume, port loading and effective compliance are uncertain. This test excludes crossover, tweeter, room and rear-port directivity. The second decimal records the simulation grid only.

## Plot precision

The image reader uses calibrated log-frequency axes, linear vertical axes and column-wise colour or contrast extraction. It suppresses grid lines, takes a weighted median ordinate and interpolates in log frequency. The CLIO figure spans roughly 443 pixels per decade, about 0.52% frequency change per pixel and 0.025 Ω or 0.085 dB vertically. WinISD gives about 407 pixels per decade and 0.13 dB or 0.0033 mm per pixel. Line widths, re-encoding and interpolation introduce further uncertainty, especially at sharp peaks. Extra samples on an interpolated curve add no independent observations.
