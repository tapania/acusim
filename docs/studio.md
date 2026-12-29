# Design and calibration

[Reproduce Pilari II](../studies/pilari/README.md) · [Examples and tests](../tests/test_studio.py) · [Command implementation](../python/acusim/studio/__main__.py)

Build as in the main README and install NumPy and SciPy, or install the `studio` extra. The original CLI and Python solver still build without these packages. CAD export needs CadQuery and ezdxf separately. All tools assume exp(+jωt) and RMS unless marked peak.

## Air passages

The regular Acusim design schema accepts three new optional duct fields. See [slit.json](../examples/slit.json), [transfer matrices](../include/acusim/physics.hpp) and [independent checks](../tests/physics.cpp).

- `gap_mm` enables a uniform parallel-plate slit. Supply the full height and the **open** area of the parallel slots. The model uses isothermal no-slip plates, dynamic viscosity 1.82e−5 Pa s, Prandtl number 0.71 and heat capacity ratio 1.4. The surface factor is tanh(q)/q with q equal to half the gap times √(jωρ/μ). The thermal argument has an additional √Pr factor. The model neglects side edges and end corrections. Adjust area along with gap when the total physical width is fixed.
- `sheet_Pa_s_m` adds upstream specific resistance divided by inlet area to the series impedance. To refer a sheet spanning a larger opening to this area, multiply the measured specific resistance by the ratio of open to gross area. This is a linear sheet without inertance.
- `loss_curve` supplies sorted [Hz, excess Np/m] pairs. Endpoint values are held outside the table and attenuation interpolates in log frequency. It adds to `loss_Np_m`. Use matched transmission data after accounting for the other model losses. This empirical correction omits dispersion.

## Design pipeline

[geometry](../python/acusim/studio/geometry.py) builds stepped cavity and port networks and closed BEM meshes with invariant physical patch areas. [system](../python/acusim/studio/system.py) adds path delays, a floor image and digital crossovers. [search](../python/acusim/studio/search.py) implements a finite-pool Gaussian process with lower confidence bound sampling, Pareto selection, Latin hypercubes and Bayesian model discrimination. [optimize](../python/acusim/studio/optimize.py) contains the explicit score, constraints and design ranges. Change them there for another brief. Search is bounded and approximate. Compare the search history, fixed-filter holdouts and the [coupled 3D assembly](../python/acusim/studio/verify.py) separately.

The simulated crossover head table in [head.csv](../studies/pilari/head.csv) can be replaced by a four-column CSV with Hz, real Pa, imaginary Pa and peak cone mm, normalized to 1 V RMS and 1 m with propagation removed. Cover 100–400 Hz. The separate 3D check uses a simplified physical head, independent of this table.

[drive](../python/acusim/studio/drive.py) solves matched lumped drivers and one common air compliance, with optional vent inertance, linear friction and quadratic pressure drop. Bℓ falls with squared displacement, stiffness rises with squared displacement, and coil resistance uses a specified copper temperature rise. Read the residual between cycles before accepting harmonic output. A fixed temperature is a scenario. There is no thermal state integration or CFD.

[panel](../python/acusim/studio/panel.py) uses tensor-product cubic Hermite plate elements and one-way baffled Rayleigh integration. Supports are ideal simply supported edges. Layers share Poisson ratio 0.3 and perfect bonding. Thin-plate modes omit shear, holes, fastener compliance, complex shell shapes and acoustic feedback. Use coupon measurements to identify effective moduli and loss factors before material selection.

[head](../python/acusim/studio/head.py) compares a closed and a slotted test chamber. The tweeter guide uses an assumed stationary cone and evaluates relative radiation only. [experiments](../python/acusim/studio/experiments.py) supplies separate calibration examples. The broadband room example in [room](../python/acusim/studio/room.py) uses rectangular image sources with constant reflection amplitudes. Refit from measured columns for a real room.

## Measurement inputs

Run `python -m acusim.studio fit KIND file.npz` for JSON results. Use the same frequency grid, drive level, geometry and time reference for all transfers. Arrays are NumPy arrays without pickle. Hz is a positive vector called `hz`.

| KIND | Other arrays | Convention |
|---|---|---|
| upper | mid, tweeter | Complex Pa [frequency, angle] with axis first, from common time reference. Cover at least 2,250–5,880 Hz with dense samples. Tests electrical LR4 at 3–4.2 kHz and bounded delay. Check measured distortion and safety independently. |
| balance | acceleration, pressure | Complex [2, frequency] for each independently driven woofer, other amp at zero. Relative amplitude and delay apply to channel B vs A. Split gain symmetrically in dB. Delay A if relative delay is negative. |
| room | mains, options | Combined complex [seat, frequency] and additional sources [option, seat, frequency]. Include the intended filters. Gain sign represents polarity. Compare with silence before using the best option. |
| loss | transmitted, reference, length_m | Two amplitudes per frequency, calibrated matched section, scalar length in m. Refuse apparent gain. |
| onset | ratio, speed, query_ratio, query_hz | Measured mouth to bore diameter ratios and peak velocities in m/s at a consistent noise threshold. Use one profile family and bore. The log regression checks ranges, not the convex hull. |

For a sequential experiment, copy the output absorber.json and add `"observed": {"9": [ ... ]}` using the actual index and the measured dB re 1 Pa at each listed frequency for a 1 V RMS sweep. Run `python -m acusim.studio fit experiment updated.json`. Set `error_db` for the expected residual. The returned posterior weighs the specified gap hypotheses. The suggested unused coupon maximizes predicted disagreement per summed cavity depth. It cannot discover an error mechanism absent from those hypotheses.
