# Lumi VII · prototype 01

This is a numerical cross-check and a proposed woofer preset for the **GRS 8SW-4HE + Dayton PC83-4 Split** speaker in Lumi-VII.zip. The cabinet, resistive head, gains, polarities, 4/0 sample delays and nominal 220 Hz acoustic crossover stay unchanged. Trial A replaces three high-pass sections and two parametric EQ sections on the woofer. Use the complete preset by itself. Retain the original for comparison. No hardware measurements were available.

## Replay

From the repository root, run the included small regression model with just the C++ CLI.

```sh
make -j4
build/acusim validate studies/lumi/check.acusim.json
build/acusim diagnose studies/lumi/check.acusim.json
```

The check model has 24 frequencies on the **finer** mesh. It misses the excursion maximum. Use the original archive for the full verification, including the dense bass sweep. The study scripts need Python 3.10+, NumPy and SciPy in addition to the Acusim extension. They read numerical data and JSON from the archive without executing its scripts.

```sh
make -j4 python
export PYTHONPATH="$PWD/python" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export LUMI=/path/to/Lumi-VII.zip
python studies/lumi/verify.py "$LUMI" build/lumi
build/acusim diagnose build/lumi/trial.acusim.json
python studies/lumi/lumi.py "$LUMI" build/variation.json --cloth 125 --port 404
build/acusim diagnose build/variation.json
python studies/lumi/filters.py "$LUMI" build/refit.json --refit
```

Archive SHA-256 `bf50acb6db3b3dabee80814d8fb419d123638f389f174f2b731e9fbeeb4a7791`. The variation command uses the **original** DSP. For a variation with Trial A call `build(data, candidate(dsp), cloth=125, port_mm=404)` from the study directory. Use the generator to change the port because its physical length also alters the volume, inlet and loss. A different shell or head requires new geometry operators.

## Results

One speaker, free field, nominal full-scale sine, 18/9 V RMS amplifier calibration before channel gain and filtering. Drive voltage depends strongly on frequency. Levels use the head centre as the distance reference. Spans are maximum minus minimum over 30–1,000 Hz at the stated distance.

| Computed metric | Original | Trial A |
|---|---:|---:|
| Peak woofer travel | 1.871 mm at 24.2 Hz | 1.461 mm at 25.2 Hz |
| Peak port speed | 6.27 m/s at 27.9 Hz | 6.11 m/s at 28.8 Hz |
| 20 Hz at 1 m | 57.74 dB | 54.71 dB |
| 30 Hz at 1 m | 81.00 dB | 81.07 dB |
| Group delay at 30 Hz including propagation | 50.82 ms | 57.38 ms |
| Response span at 1 / 2 / 3 m | 1.195 / 1.404 / 1.689 dB | 1.125 / 1.256 / 1.633 dB |
| On-axis sum at 220 Hz | 82.04 dB | 82.06 dB |
| Split polarity inverted at 220 Hz | 41.62 dB | 42.40 dB |
| Head peak travel | 0.275 mm | 0.275 mm |

The woofer moves less below the vent tuning frequency. Nominal excursion already has substantial margin. Retain the original if the extra 6.6 ms near 30 Hz matters more than the 22% reduction in peak travel. The 0.07 dB change at 30 Hz is smaller than plausible build variation. Both versions use the same head filters. A gain of 0.07 dB is a simulation result with no established audible significance.

**Directivity.** Trial A's far-field front minus rear is 0.45 dB at 30 Hz, 10.26 at 220, 22.79 at 250, 19.44 at 315, 15.32 at 500, 14.61 at 630 and 7.01 at 1 kHz. The useful rejection concentrates in the lower midrange. A deep isolated null overstates broadband performance. In the 250–630 Hz samples the lowest rejection is 14.61 dB with nominal fabric. At 90 Pa·s/m it falls to 12.25 dB even though rejection at 250 Hz improves. Adding an illustrative 0.010 kg/m² reactive sheet mass lowers 315 Hz rejection to 15.68 dB. This parameter is acoustic lumped mass, not a prediction from fabric weight.

## How to read the evidence

- The original archive supplies exterior and head-interior boundary operators, including the rear pad model. The importer eliminates coupled slot velocities using modal propagation and the resistive sheet. A segmented lossy transmission line represents the 26.48 L bass chamber with closed stubs, inlet and leak. The resulting dense six-terminal load and probe matrices feed the native coupled solver. It computes the motors, back EMF, vent propagation and complex pressure sums. The two drivers stay electrically connected even in muted-branch tests.
- The simulated original agrees with the archive's rounded response, distance and horizontal data to within 0.000001 dB across 146 frequencies. Both models share boundary data and assumptions. This tests reduction, coupling, units and DSP. Independent checks include a known resistive load in the test suite, direct digital response against SciPy, and a 30.1 Hz lumped Helmholtz estimate versus the coupled 29.9 Hz cone minimum. The dry-mass conversion mirrors the archive's one loaded woofer face and two head faces.
- At the 22 finer-mesh samples inside the band, the largest Trial A difference from the interpolated main grid is 0.055 dB or less on axis and 0.63 dB or less in front-to-back difference. Reducing the bass line step from 4 mm to 1 mm changes on-axis levels by less than 0.001 dB. These checks cover selected numerical errors only.
- The bass run uses a 0.1 Hz grid over 10–110 Hz. It interpolates complex geometry operators and recomputes cavity, motor, duct and DSP solutions. When the verifier reconstructs 19 withheld samples, the largest on-axis level error is below 0.0004 dB. Use this grid for group delay and excursion peaks. Sparse frequency derivatives in the other tables are approximate.
- The optimizer screens a nominal system and three variations, reusing the modeled woofer response with a filter ratio below 101 Hz. Its residuals penalize excursions, flow, voltage, response error, delay and crossover disturbance. Every reported result re-solves the two-channel system. The coefficients in `filters.py` are frozen for regression. The optional nonlinear refit can move with solver and floating-point differences. Trial A's float32 coefficient rounding changed woofer magnitude by at most 0.027 dB for outputs above −40 dBFS. Check arithmetic precision and internal headroom on the actual processor.
- We evaluated 26 cases including nominal and 48 additional combinations on a separate low-frequency grid with seed 37491. These span ±1 L, 12–44 mm effective correction, QL 5–15, Qp 20–40, up to 20% higher woofer resistance, ±10% moving mass and stiffness and 0.055–0.31 Np/m attenuation at 250 Hz. Travel decreased in 48/48 by 17.9–23.9%, peak vent speed decreased in 48/48 and the sampled bass span narrowed in 46/48. These are exploratory scenarios with assumed ranges. They do not predict production yield.
- The operator omits the plinth, feet, cabinet flex and room. Port flares and the plinth gap are only approximated through end loading. Nonlinear suspension, breakup, thermal compression and flow noise are outside scope. The 12 m/s duct threshold is a screening choice. The study cannot establish the treble balance, listening quality or maximum clean output. Treat the response above 1 kHz as unverified. Confirm the inputs against the [GRS](https://www.parts-express.com/pedocs/specs/Spec%20Sheets/292-816--grs-8sw-4he-spec-sheet.pdf) and [Dayton](https://www.parts-express.com/pedocs/specs/295-154--dayton-audio-pc83-4-specifications.pdf) sheets and measure the actual units.

## Prototype sequence

1. Keep the 68 mm bore and 394 mm physical vent adjustable. Sweep woofer impedance at low level without DSP, with the box sealed around the driver, vent open and plinth installed. Compare the entire two-peak trace to `impedance.csv`. The model predicts peaks near 16.6 and 44.1 Hz and an impedance minimum at 28.7 Hz. Check cone motion at constant voltage near 29.9 Hz and the port response separately. Rule out leakage and end-loading differences before trimming. If tuning is high, try a removable extension. If low, try a shorter insert. Recheck the trace.
2. Start the head with symmetric replaceable cloth around 120 Pa·s/m. Compare 110, 120 and 130 with the same rear pad. Measure front, side and rear at equal distance in a reflection-controlled setup. Use the broad 250–630 Hz rejection and on-axis response together. Time gates must retain the frequencies under test.
3. Check low-level voltage calibration, output order and signed gains first. Use one complete 48 kHz preset, start at −30 dB relative to the modeled excitation and verify the actual output levels. There is no limiter. Measure each branch, sum and reversed sum on axis at 1 m. Restore polarity after the test. Trial A predicts 75.99 and 76.10 dB for the two branches at 220 Hz before trim, with 0.94° phase difference. Check delay and level around the crossing before using EQ. Confirm the treble separately through 20 kHz at several angles.
4. Save a calibrated sweep with columns `hz,spl_db` and increasing frequency. Match the applied attenuation. Compare only like conditions. A room sweep alone cannot validate a free-field bass prediction.

```sh
PYTHONPATH=python python -m acusim.compare build/lumi/trial.acusim.json measurement.csv --probe axis_1m --trim-db -30
```

The JSON result retains absolute error, mean offset, error after removing the offset and each residual. See the [design contract](../../docs/design.md#measurement-comparison). The main diagnostics use the native 146 frequencies. Use `verification.json` and `*.bass.csv` for the denser bass maxima.

## Driver spread and gain adjustment

The [driver study](drivers.py) consumes the full Trial A input from `verify.py`. It also exports a predicted FRD trace and two one-volt ZMA traces with muted companion motors. Keep them separate from measurements of a prototype.

```sh
PYTHONPATH=python python studies/lumi/drivers.py build/lumi/trial.acusim.json build/driver-study
```

We tested 256 independent Latin-hypercube combinations using a fixed seed of 479. Each driver varied by ±10% compliance and ±5% dry mass, force factor and DC resistance. These deliberately broad independent ranges serve as sensitivity probes. The result does not estimate manufacturing yield or model mechanical changes to the rod frame.

With fixed gains the 30–1,000 Hz on-axis peak-to-peak span ranged from 0.74 to 2.59 dB. Its median was 1.32 dB. The central 90% interval was widest at 660 Hz, about 1.50 dB wide. Single-parameter endpoint checks found about 0.98 dB difference from the woofer force-factor range at 150 Hz and 0.95 dB from the Split force-factor range at 980 Hz.

For each simulated pair we varied the two gains within ±2 dB using 128 candidates. We fitted the even-indexed frequencies, then used the augmented equations on the odd-indexed ones. Against the 82 dB target, median held-out RMS error fell from 0.327 to 0.150 dB. It decreased in 252 cases, stayed unchanged in one and increased by at most 0.003 dB in three. The tested gains are specific to their hypothetical units. For a physical pair, check level and delay per channel first. Recheck on independent sweeps before adding narrow filters. The held-out frequency data share the underlying model and provide no experimental validation.

The [Lumi polar comparison](../../docs/polar.md) explains why a 1 m rear microphone near the crossover should be compared with the 1 m prediction. The far-field front-to-back value differs by about 5 dB at 220 Hz.
