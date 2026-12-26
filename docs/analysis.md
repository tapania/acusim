# Response and tolerances

[Implementation](../src/analysis.cpp) · [Tests](../tests/test_analysis.py) · [Tolerance input](../studies/workflows/tolerance.json)

`build/acusim analyze @reflex` reports spectral crossings, phase, delay and limiting components. Choose `probe` and `reference_db` for a known passband. Inspect phase steps near nulls. Supply `unwrap_delay_ms` and use finer frequency sampling for long delays.

## Electrical load and attainable SPL

Per-coil voltage/current includes other active excitations. For single-port impedance see [measurement export](measure.md). Headroom scales the linear solution to the first supplied limit. Check heat, compression and distortion on hardware.

## Tolerances

Run `build/acusim job tolerance | build/acusim tolerance -`. Inspect endpoint sensitivity, sampled envelopes and the replayable `worst_design`. These stratified samples describe the supplied ranges. They do not predict manufacturing yield.
