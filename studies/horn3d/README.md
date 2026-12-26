# 3D horn measurements

```sh
make -j4 all python
PYTHONPATH=python python studies/horn3d/validate.py --out build/horn3d
```

[Validation runner](validate.py) · [Geometry and microphone arc](measure.py) · [Beamwidth inputs](keele.csv) · [Circular controls](round_check.py) · [Solver limits](../../docs/horn3d.md)

## Freestanding horns

D. B. Keele Jr., [AES preprint 1038](https://aes.org/publications/elibrary/elibrary-page/?id=2394), 1975. [Paper](https://audioroundtable.com/misc/Keele_Horn_Design_AES_1038.pdf), Figs. 19b–c and Appendix 3. Nine third-octave bands from 315 Hz through 2 kHz on each horn. The CSV uses the printed −6 dB widths. Raw microphone traces and exact CAD were unavailable.

| Mean absolute width error | Horizontal | Vertical | Combined |
|---|---:|---:|---:|
| Previous solver and geometry, commit 2954c48 | 4.82° | 8.31° | 6.56° |
| Reconstructed pressures, previous geometry | 4.87° | 8.67° | 6.77° |
| Reconstructed pressures and revised drawing contours | 4.66° | 5.47° | 5.06° |

The main gain came from correcting the geometry. The old model used flange dimensions for the clear mouth. The new one estimates the interior lip from the drawings, including a 402 mm clear height within the 432 mm overall height. The 14 mm virtual apex offset, curved sector, 7 mm transverse shell and uniform inlet remain assumptions. No beamwidth fitting. The largest error is HR9040 vertical at 500 Hz, 126.2° predicted against 144° measured. HR6040 horizontal mean error increased from 4.94° to 6.08°.

The probe rotates about the flange at 3.5 m plus depth. Each band averages squared pressure per squared throat flow at three logarithmic midpoints. The reported width doubles the interpolated first −6 dB crossing. Generic `polar` uses far-field tones.

Refining from 3,960 to 7,224 faces shifted widths by 0.71° on average and 2.17° maximum. Changing shell offset from 4 to 10 mm shifted widths by 1.18° on average. At the highest tone the longest edges allow just 1.79 and 1.60 elements per wavelength. Treat upper bands as provisional.

## Baffled circular horns

[Post and Hixson data and digitization](../horn/README.md). Both runs use 16 cells per side and 36 axial segments, with nominal dimensions unchanged. Errors are RMS across the exponential and tractrix horns.

| Comparison | Samples | Previous | Current |
|---|---:|---:|---:|
| Measured relative off-axis level at mouth ka = 2, 4, 10 | 108 | 0.72 dB | 0.61 dB |
| Relative off-axis level against separate axisymmetric FEM | 108 | 0.117 dB | 0.070 dB |
| Complex impedance normalized by ρc / throat area | 70 | 0.0659 | 0.0549 |
| On-axis coefficient, Eq. 4.24 | 70 | 3.06 dB | 2.91 dB |
| Axial shape relative to ka = 4 | 68 | 0.51 dB | 0.48 dB |

The on-axis coefficient remains 2.87 dB high on average. No gain adjustment has been applied. Absolute sensitivity remains unverified.

Inspect `beamwidth.csv`, simulated `cuts.csv`, `round.csv`, `loading.csv`, `results.json` and the editable HR model files in the output directory.
