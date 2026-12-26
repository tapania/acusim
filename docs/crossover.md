# Passive crossovers

[Example circuit](../studies/crossover/two_way.json) · [Solver and discrete search](../src/crossover.cpp) · [Tests](../tests/test_crossover.py) · [Benchmark](../studies/crossover/benchmark.py)

```sh
build/acusim job parts | build/acusim crossover - > build/selected.json
```

Each active driver's `connections` entry orders its positive and negative electrical nodes. Reverse the pair for inverted polarity. A common RMS source and `source_ohm` replace individual drives and DSP. The acoustic load stays coupled.

Use `r_ohm`, `l_mH` or `c_uF` per part. Resistance alongside L or C is series loss. Check `summary.feasible`, minimum impedance, source current, part dissipation and travel. Discrete `vary` choices produce a fixed circuit in `search.job` for [polar analysis](polar.md).
