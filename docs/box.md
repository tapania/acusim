# Box sizing

[Starter job](../studies/workflows/box.json) · [design_box](../python/acusim/box.py) · [Alignment and panel tests](../tests/test_box.py)

```sh
build/acusim job box | python -m acusim.box -
build/acusim job box | python -m acusim.box - --design-only | build/acusim diagnose -
```

Choose `sealed` with either `qtc` or `net_l`, or `vented` with net volume, tuning and tube dimensions. The [Helmholtz estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC3231073/) uses total end correction per vent. Cut to `physical_mm`. The modeled `duct_mm` includes the internal correction and the radiation solver loads the outside. Verify panel clearance, displacement and measured tuning.
