# Reproduce the results

Use `make -j4 test` and `make -j4 bench`. These numbers come from a shared Linux x86-64 environment with GCC 14.2, `-O3`, standard floating-point semantics and one thread per benchmark. Timings vary with load. Compare variants within one run. The baselines are local C++ implementations. No relative speed claim against AKABAK, BEAT, electroacPy or other external software follows from these tests.

## Can two woofers steer bass?

```sh
make -j4 python
PYTHONPATH=python python scripts/check_cardioid.py
```

The [cardioid example](../examples/cardioid.json) places a centered 80 cm² piston on each end of a 160 × 200 × 360 mm cabinet, with separate 4 L sealed rear volumes. Two ideal amplifiers drive the pistons. Their volume velocities and the mean pressure on each face are coupled by a 2 × 2 complex exterior impedance matrix. A negative signed drive reverses polarity. All transducer parameters are illustrative.

The 512-candidate search compares 11 logarithmically spaced frequencies from 95 to 210 Hz at one metre. The desired levels at front, rear and side are 87, 71 and 81 dB. Peak excursion is limited to 4 mm per driver and real input to 20 W combined. A 192-panel surface yields a reusable response for each of the 11 frequencies. Two unit drives per frequency give 22 coupled transfer columns.

| Quantity | Initial | Selected |
|---|---:|---:|
| Front voltage, V RMS | 5.000 | 2.591 |
| Rear voltage, V RMS with polarity | −3.500 | −3.491 |
| Rear delay, ms | 0.650 | 1.450 |
| Joint RMS target error, dB | 6.641 | 1.802 |
| Maximum one-way peak travel, mm | 1.568 | 1.094 |
| Maximum net real input, W | 5.235 | 2.656 |

A second sweep keeps the selected gains and delay fixed. The seven test frequencies were excluded from tuning. Grid refinement doubles the cells along every axis while keeping both radiators and all cabinet dimensions fixed. The table shows front level minus rear level in dB.

| Triangles | 98 Hz | 111 Hz | 125 Hz | 143 Hz | 169 Hz | 185 Hz | 203 Hz |
|---|---:|---:|---:|---:|---:|---:|---:|
| 192 | 14.37 | 14.93 | 15.30 | 15.48 | 15.22 | 14.80 | 14.09 |
| 768 | 14.38 | 14.94 | 15.33 | 15.53 | 15.30 | 14.89 | 14.20 |

![Simulated gradient array](cardioid.svg)

Pass `docs/cardioid.svg` as the script's optional output argument to regenerate the figure. Refinement checks one discretization sensitivity. It cannot establish physical accuracy. The point models omit leakage, flex, driver mismatch and DSP quantization. Rear rejection is sensitive to gain and phase matching. Check tolerances and measure both radiators independently before relying on cancellation.

## Which optimizations matter?

| Workload | Baseline | Optimized | Ratio |
|---|---:|---:|---:|
| Piston impedance, ka ≤ 4 | 39.9 ns | 11.3 ns | 3.53× |
| Conical segment | 111.9 ns | 39.1 ns | 2.86× |
| Sealed network | 390 ns | 187 ns | 2.08× |
| 6 segments | 3.77 µs | 0.975 µs | 3.87× |
| 24 segments | 28.7 µs | 2.55 µs | 11.24× |
| 60 segments | 320 µs | 6.22 µs | 51.44× |
| Exterior, 432 faces and four independent patches | 380 ms | 39.1 ms | 9.72× |

- The [piston benchmark](../bench/physics.cpp) compares a direct series with fitted analytic functions. Independent quadrature over 1,001 points gave maximum normalized absolute error 5.45 × 10⁻¹⁵. The horn baseline approximates the cone with 16 cylinders. The exact Webster expression differs by up to 1.64% in this benchmark.
- The [network benchmark](../bench/network.cpp) uses the same component kernels in both solvers. It compares augmented pivoted elimination with a precompiled sparse pressure solve, including residual checks. A straight flare can use one section. Long chains demonstrate scaling for designs with many taps and changes in profile.
- The [exterior benchmark](../bench/bem.cpp) compares four independent solves with shared factorization and half-turn symmetry on a favorable symmetric case. The largest absolute complex field difference was 1.26 × 10⁻¹⁴ Pa. See [sphere errors and limits](bem.md) for a separate accuracy check.

### Search ablation

`build/bench_search` alternates the order of two methods over seven rounds and checks identical returned settings and augmented replay metrics. Each method uses the same candidate generator and static acoustic basis. The baseline evaluates the entire frequency grid through the network for each candidate. The faster variant prunes on lower bounds and caches unit drives when only gain, delay or crossover settings vary. Both include the final replay. Times exclude initial radiation precomputation, mesh solving, file I/O and process startup.

| Template | Candidates | Full evaluation | Accelerated | Ratio |
|---|---:|---:|---:|---:|
| Reflex | 256 | 11.84 ms | 5.72 ms | 2.07× |
| Tapped horn | 512 | 58.19 ms | 41.43 ms | 1.40× |
| Two-way | 256 | 17.83 ms | 4.34 ms | 4.11× |
| Cardioid | 512 | 7.01 ms | 1.91 ms | 3.67× |

On the reflex example, the search evaluated 13,075 of 30,976 possible frequency samples. The winning design uses 11.56 L plus duct air, a 178 mm effective path and 2.80 V RMS. Its RMS target error fell from 7.75 to 0.17 dB over 42–250 Hz under the ideal baffled-piston model. These dimensions and this precise error are simulation outputs, with no baffle-step or real-driver correction.

### What transferred from the other solvers

Sudoku's compact state suggests representing a neighborhood as a single 64-bit mask. Min-degree elimination updates fill by word operations. The resulting scatter indices are reused across frequencies and parameter changes. Shtuka-SAT's structural specialization and independent witness checking suggest treating the sparse solution as a proposal. Acusim reconstructs all physical variables and checks the original equations, with a pivoted fallback for difficult frequencies. Candidate search uses nonnegative objective bounds for early rejection. No SAT encoding is involved.
