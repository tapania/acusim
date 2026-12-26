# Finite fields, room paths and impulse response

Start with the included jobs. These are synthetic examples.

```sh
build/acusim job field | build/acusim simulate - --csv > build/plane.csv
build/acusim job room | build/acusim room - > build/seats.json
build/acusim job impulse | build/acusim impulse - > build/impulse.json
```

For [axisymmetric horns](horn.md), measure xyz from the mouth centre. The Rayleigh integral requires forward points at least 1.5 mouth radii away.

## Microphones at finite distances

Use `points_mm` in a design to specify 1–720 xyz positions in place of `angles_deg` and `distance_m`. Results preserve their order and use IDs `p0`, `p1`, etc. This works in the ordinary simulator, diagnostics, analysis, tolerance runs, optimization and passive crossovers. Imported boundary data must already contain the desired fields. The [polar command](polar.md) replaces finite positions with angular sampling.

```python
import acusim as ac
from acusim.design import probe_plane

d = ac.job("field")
d["points_mm"] = probe_plane([-200,0,110], [400,0,0], [0,0,300], (11,9))
out = ac.simulate(d)
levels = [p["spl_db"] for p in out["samples"][0]["fields"]]
grid_db = [levels[i:i+11] for i in range(0,len(levels),11)]
```

`probe_plane` takes an origin, two edge vectors and two counts. Both edges include their endpoints. The first index varies fastest. The example samples a horizontal slice 20–320 mm in front of the cabinet. Keep the coordinate origin consistent when moving the mesh or comparing measurements.

**Finite baffle.** For a [closed BEM mesh](bem.md), `bem::solve_points` evaluates the full single- and double-layer potentials at each exterior point, using the same surface solution as the far-field calculation. Analytic static kernels handle close triangles. The model rejects points on or inside the solid. Subdivide panels until the probe result stabilizes, especially near edges, radiator discontinuities and narrow gaps. The exterior solution cannot predict pressure inside the chamber. A pulsating sphere test at three radii and three dimensionless frequencies checks complex pressure to within 3.5% on a 432-triangle mesh. Curved boundary faceting and the constant basis account for part of the error.

**Infinite baffle.** Each uniform circular piston uses its own centre and a +z normal. Points must lie forward of all baffle planes. The Rayleigh integral uses rings centred on the microphone projection. Full rings integrate analytically. Partial-ring arcs use transformed Gauss quadrature. On-axis pressure per unit volume flow reduces to ρc [exp(−jkz) − exp(−jk√(z²+a²))] / S with radius a, area S and microphone height z. The tests compare the off-axis implementation with independent two-dimensional integration over the disk. This model omits mutual acoustic loading and cabinet diffraction. The usual far-field direction and distance remain available for fast angular studies.

## Rectangular rooms

```python
import acusim as ac
job = ac.job("room")
job["listeners_m"].append([2,1.1,3.3])
r = ac.room(job)
print(r["modes"][:3], r["direct"], r["samples"][0]["fields"])
```

The example is a 4 × 2.6 × 5.5 m room with two identical inward-facing cabinets. Its original three seats give 150 paths through order two. Its lowest axial mode is near 31.18 Hz. The calculated diffuse decay time is 0.427 s. Neither estimate establishes that a given seat will exhibit a peak at exactly that frequency.

| Job field | Meaning |
|---|---|
| `design` | Speaker design. The room supplies the observation directions and retains the frequency grid and drive. |
| `size_m` | Width, height, depth in metres. +x right, +y up, +z forward. Positions are relative to the minimum corner. |
| `sources` | One to sixteen identical speakers. Each needs `position_m` for the model origin. Optional `yaw_deg` rotates +z toward +x. `gain_db`, `delay_ms` and `polarity` (1 or −1) set coherent drive relative to the design. |
| `listeners_m` | One to 64 xyz triples. All positions must be strictly inside the room. |
| `absorption` | Six energy absorption fractions in [0,1] ordered x−, x+, y−, y+, z−, z+. The third entry is the floor. |
| `order` | Reflection count per path, 0–8. Default 2. Zero returns the direct field only. |
| `mode_max_hz` | Highest rigid rectangular mode to list. Default 200. Use 0 to suppress the list. |
| `crossover` | Optional [fixed passive network](crossover.md), with the design supplied separately. |
| `omni_probe` | Required only for imported loads. Names a one-metre far-field reference asserted to be omnidirectional throughout this sweep. Use only in a verified compact-source band. |

The [image source method](https://pyroomacoustics.readthedocs.io/en/pypi-release/pyroomacoustics.room.html) here mirrors receivers to preserve the actual departure direction from each speaker. Each path uses that direction's complex far-field pressure at 1 m and scales it by exp(−jk(r−1))/r. Every reflection contributes √(1−α) in pressure. This assumes positive, real, frequency-independent reflection coefficients. All paths add coherently. `direct_pa` omits reflections. `mean_energy_db` uses the arithmetic mean of squared pressures across the seats. Paths beyond the chosen order, scattering, inter-speaker coupling, boundary feedback into the driver and the reverberant tail are omitted. Use a cabinet mesh to include rear radiation. Keep distances large relative to the radiator and its far-field transition. Compare multiple orders to see the effect of truncation. The limits are 32,768 paths and eight million path-frequency pairs, subject to the existing basis-size limit.

The separately listed standing-wave frequencies follow c/2 times the Euclidean norm of the three integer indices divided by their corresponding dimensions. The separate Sabine decay estimate uses 24 ln(10) V / (c Σ αᵢSᵢ). At zero total absorption it is null. Finite path summation cannot resolve high-Q room modes reliably. Do not equate spatial averages from this job with the standardized-angle predicted-room curve in `polar`.

## Band-limited impulse and step

```python
import acusim as ac
d = ac.example("sealed")
r = ac.impulse(d, sample_rate_hz=4096, fft_size=4096, high_hz=900, taper=.05)
print(r["peak_ms"], r["last_tenth_energy_fraction"])
```

The CLI takes a job with `design`. The optional settings are `sample_rate_hz` (48,000 by default), `fft_size` (power of two, 32–32,768, default 2,048), `low_hz`, `high_hz`, `taper` (0–0.5), and a zero-based `probe` index. A fixed `crossover` and a `room` object are optional. Both omit the nested design. When using a room, put the crossover at the top level and select a listener with `probe`.

The simulator solves at every positive DFT bin inside the band, replacing the original sweep after validating the design. DC, Nyquist and unrequested bins are zero. At least two positive bins must remain. Imported acoustic matrices cannot be resampled by this command. Choose a physically defensible band below the DSP Nyquist frequency. The transform sample rate does not change a filter's sample rate. Each BEM bin requires a solve, so start with short transforms and coarse geometry.

The output `impulse_pa` is the discrete pressure response to a unit sample through the specified drive, with no arbitrary peak normalization. `step_pa` is its running sum. The cosine taper rolls off both band edges across the selected fraction of the interval from one bin before through one bin after the band. Set it to zero to test exact Fourier recovery. Frequency resolution is sample rate divided by FFT size. A 2,048-point transform at 48 kHz has 23.44 Hz bins and is unsuitable for detailed bass work. Lower the transform rate or increase length. Finite bandwidth produces ringing around transients. The inverse DFT is periodic and long delays can wrap to the start. Double the record length and inspect `last_tenth_energy_fraction` before using a peak as an arrival time. A measured impulse includes real driver breakup, room decay and microphone response absent from this model.
