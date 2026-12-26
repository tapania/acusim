# Measurement import and driver fits

[CLI and Python](../python/acusim/measure.py) · [Synthetic measurements](../studies/measure/synthetic.py) · [Tests](../tests/test_measure.py) · [Physical data](../studies/replication/README.md)

```sh
python -m acusim.measure export @reflex build/on-axis.frd --probe 0
python -m acusim.measure export @reflex build/woofer.zma --driver woofer
python -m acusim.measure fit free.zma mass.zma --sd-cm2 120 --air-mass-g 1 --added-mass-g 9 --lr2
```

FRD uses Hz, dB SPL and degrees. ZMA uses Hz, ohms and degrees. Complex fits require phase. Pressure export keeps drive and DSP. Impedance export uses 1 V on the selected coil with all other sources at zero and filters bypassed.

Install the `fit` extra for SciPy. Pair the free-air sweep with one known added mass or a `--sealed-l` fixture. Inspect diagnostics, then validate on a separate load. Use measured air-mass correction for the dry moving mass.

## Frequency-dependent driver

[Coil and suspension equations](../src/network.cpp) · [Speakerbench model](https://speakerbench.com/manual/) · [Fitting experiment](../studies/replication/replicate.py)

`l2_mH` and `r2_ohm` add a shunted inductance in series with the main coil. Optional `ke_ohm_sqrt_s` adds a parallel semi-inductive branch. Use `creep_beta` with `creep_hz` for logarithmic compliance. Check extrapolation outside the fitted band.
