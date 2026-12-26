# Reproduce the 3D horn experiments

```sh
make -j4 all python
export PYTHONPATH="$PWD/python"
python3 studies/horn3d/validate.py --out build/horn3d
build/acusim polar build/horn3d/HR6040.json > build/hr6040-cuts.json
```

All inputs are local. Allow several minutes for the mesh, frequency and thickness sweeps. For a smaller centre-frequency run use `python3 studies/horn3d/measure.py 8 16`. See [solver and meshing details](../../docs/horn3d.md).

## Freestanding physical horns

D. B. Keele Jr., [What's So Sacred About Exponential Horns?](https://aes.org/publications/elibrary/elibrary-page/?id=2394), AES preprint 1038, 1975. [Paper and anechoic polars](https://audioroundtable.com/misc/Keele_Horn_Design_AES_1038.pdf), Figs. 19b–c and Appendix 3, printed pp. 21–22 and 29–32. `keele.csv` transcribes the horizontal and vertical −6 dB beamwidth annotations for nine consecutive third-octave bands, 315 Hz through 2 kHz. These are measurements with the driver attached. We do not have the raw microphone traces.

| Published input | HR6040 | HR9040 |
|---|---:|---:|
| Nominal horizontal × vertical coverage | 60° × 40° | 90° × 40° |
| Mouth width × height | 828 × 432 mm | 1003 × 432 mm |
| Depth | 577 mm | 560 mm |
| Vertical transition to straight sides | 236 mm | 165 mm |
| Throat diameter | 33.02 mm | 33.02 mm |

The model approximates each horn from the two drawings. It uses the published hyperbolic-exponential area law with T = 0.6 and cutoff 360 Hz, a 12.7 mm round-to-rectangular transition and a 40° included vertical wedge beyond the transition. Our interpolated lip flares start at 58% of length horizontally and 80% vertically. We assumed a 14 mm virtual apex offset, a curved sector across the mouth, sharp rectangular corners after the inlet and a 7 mm transverse shell offset. The drawings do not fix these choices or give a complete rear housing. The mesh models a closed rear face. A uniform inlet replaces the actual compression driver. No measured beamwidth was used as an optimizer target.

The original microphone was 3.5 m from the mouth, with the horn rotating about its rear driver flange. We rotate the finite probe at a radius of 3.5 m plus depth about the inlet origin. For each cut we sample 0° through 120° in 1° steps. The measurement used third-octave pink noise. Our approximation averages pressure squared per squared throat flow at three logarithmically spaced midpoints in each band, normalizes to the on-axis band energy, then doubles the interpolated first −6 dB crossing. The uniform volume-flow spectrum is an assumption. The dummy driver's transfer cancels out at each frequency. The generic `polar` command uses extrapolated far-field tones and therefore answers a different question.

### Results in degrees

| Beamwidth | N | Mean absolute difference | RMS difference | Largest absolute difference |
|---|---:|---:|---:|---:|
| HR6040 horizontal | 9 | 4.94 | 5.79 | 10.62 |
| HR6040 vertical | 9 | 7.95 | 9.62 | 20.67 |
| HR9040 horizontal | 9 | 4.71 | 5.63 | 10.90 |
| HR9040 vertical | 9 | 8.66 | 11.26 | 25.49 |
| Both horns, both planes | 36 | 6.56 | 8.43 | 25.49 |

The largest difference was vertical at 500 Hz on the HR9040. The drawing-based model gives 118.5°, against 144° measured. The smaller HR6040 at 1 kHz gives 68.4° × 56.6° against 62° × 62°. Geometry, driver illumination, band weighting and discretization all contribute uncertainty. The results support comparative coverage studies. Recheck the intended hardware before finalizing a crossover or tooling.

The standard mesh has 3,960 triangles and 1,040 independent unknowns. The finer one has 7,224 and 1,904. Across 36 beamwidths the refinement shifted predictions by 1.00° mean absolute and 2.88° maximum. Changing the transverse shell offset from 4 to 10 mm on the standard grid shifted them by 1.20° mean absolute and 4.50° maximum. These checks are specific to beamwidth. Even the finer meshes have only 1.63 and 1.31 longest-edge elements per wavelength at the highest sampled tone. That is below the six-element screening guideline. Treat high-frequency values as provisional, especially fine lobes and absolute levels. The study does not extrapolate to the higher bands printed in the paper.

## Independent circular control

[Post and Hixson measurements](../horn/README.md) provide known baffled circular geometries and measured near-field reconstructions of the far-field patterns. The new 3D boundary solver uses 16 cells per side and 36 axial segments, with no axisymmetric equations. Across 108 normalized off-axis levels at mouth ka = 2, 4 and 10, RMS differences were 0.72 dB against the physical data and 0.12 dB against the separate axisymmetric finite-element solution. The largest differences were 2.19 and 0.40 dB respectively. The ka = 24 curves are outside this mesh study. The pressure comparisons exclude 0° because it is the normalization point. They do not validate absolute SPL.

### Inlet load and on-axis response

The same 3D meshes were tested against the digitized complex throat impedance in Figs. 4.26–4.29. The comparison uses 35 values of mouth ka from 1 to 9.5 per profile. With impedance normalized by ρc divided by throat area, the RMS magnitude of the complex difference is 0.0495 for the exponential and 0.0790 for the tractrix horn, or 0.0659 across all 70 samples. The maximum difference is 0.159. These are dimensionless absolute errors.

We also tested the on-axis coefficient from Eq. 4.24 against Figs. 4.32–4.33, using 20 log10 |kr p_axis / p_throat| at r = 1 m. The 3D prediction averages **3.02 dB higher** than the digitized curves (3.06 dB RMS). Referencing each curve to its value at ka = 4 gives a shape error of 0.51 dB RMS across 68 remaining samples. The level discrepancy is unresolved and also occurs in the axisymmetric study. No correction is applied. These data do not establish an absolute sound pressure calibration.

## Outputs and regression checks

- `HR6040.json` and `HR9040.json` are editable approximate geometries with centre-frequency grids. Use `measure.py` for the microphone arc and band integration.
- `beamwidth.csv` compares measurement, standard mesh, refined mesh and shell variations. `cuts.csv` contains the fine simulated angular response. Only the annotated widths are physical inputs.
- `round.csv` compares directivity with the physical and numerical circular controls. `loading.csv` includes complex loads, axial coefficients and errors. `results.json` records aggregate errors and actual mesh resolutions.
- `make -j4 test` checks the analytical rectangular-aperture limit, round FEM comparison, coupled vs single-domain exterior solutions, mouth continuity, rear radiation, power and symmetry, displaced throats, surface response, input rejection, workflow integration and selected measured bands.
- `make -j4 bench` times a 608-panel free horn at 1.8 kHz, comparing 181 complex field values and impedance against the full matrix with symmetry disabled.
