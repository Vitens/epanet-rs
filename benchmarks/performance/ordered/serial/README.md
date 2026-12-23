# Single-thread performance on benchmark.inp

The custom solver took **89.98 ms** for the one-day simulation, down from **125.85 ms**. This saves **28.5%** of solve time. The solver advances all 97 reports in time order, starting each step from the preceding solution. The default `solve_hydraulics(false)` uses the calling thread only on this network.

**14 of 15** solves finished below 100 ms. The middle half ranged from 88.83 to 91.08 ms. The slowest took 116.91 ms. This is a median performance result, with no worst-case time guarantee.

![Single-thread solve time for each of the three changes](steps.svg)

## Changes by commit

All times are medians in milliseconds. Each saving is relative to the preceding Rust revision for one day.

| Revision | Change | One day | Saved | Five days |
| --- | --- | ---: | ---: | ---: |
| `c00e048` | Previous ordered solver | 125.85 | | 596.24 |
| `181c9e6` | Group paths by length and prepare fixed calculations | 112.41 | 10.7% | 512.89 |
| `dd3b55b` | Determine flows by continuity and recover heads after convergence | 98.82 | 12.1% | 456.81 |
| `03282bb` | Accumulate head loss gradients directly | **89.98** | **8.9%** | **416.38** |

The first step groups paths of equal length so their inner loops run for predictable numbers of iterations. Matrix contributions still use the original order. The solver prepares the flow thresholds for pipes and constant gradients for throttle valves once per simulation. It also skips unpatterned zero demands when the global multiplier is finite.

The second step uses conservation of mass. On a path, flow through a segment equals the incoming flow minus upstream withdrawals, with the sign adjusted for link direction. A dead-end branch carries its downstream demand from the first undamped iteration onward. All links still contribute to convergence checks. The solver recovers interior heads once using the last linearization. If the first iteration converges, branch head losses use the flow entering the step.

The final step evaluates the gradient and offset of the linearized Darcy–Weisbach head loss directly. This removes reciprocal conversions inside the path loop. The custom sparse factorization, convergence settings and report schedule are unchanged. The [network reduction criteria](../../../reduction.md) limit where these changes apply.

## Phase timings

| One day | Read | Initialize | Solve | Total |
| --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5 | 32.06 | 10.76 | 593.99 | 638.23 |
| Previous Rust, one thread | 20.03 | 9.30 | 125.85 | 155.21 |
| Current Rust, one thread | 20.22 | 9.25 | **89.98** | **120.32** |
| Current Rust, four workers | 20.71 | 9.32 | 77.20 | 107.16 |

The one-day single-thread solve was 6.60× as fast as EPANET with equivalent result collection. Totals are medians of the per-run sums. The five-day file has 481 reports. Its single-thread solve took **416.38 ms**.

## Numerical agreement

Every comparison passed the [benchmark tolerance](../../README.md#numerical-agreement) of `0.01 + 0.001 × max(|a|, |b|)`. Both durations included every reported head and flow. Comparisons to EPANET omit eight reservoir demands because their meaning differs between the two libraries. Comparisons within Rust include them.

| Maximum absolute difference | Head (m) | Flow (m³/h) | Demand (m³/h) |
| --- | ---: | ---: | ---: |
| Previous Rust, one day | 6.38 × 10⁻⁸ | 0.0000383 | 0 |
| Previous Rust, five days | 2.40 × 10⁻⁷ | 0.0000722 | 0 |
| EPANET 2.3.5, both durations | 0.0000163 | 0.00236 | 0 |
| Current four-worker mode, both durations | 0 | 0 | 0 |

Only the first change preserves the previous Rust values exactly on this benchmark. The continuity and gradient calculations change the order of floating-point operations. The independent full-junction regression on five days also passed, with maximum differences of 0.00000174 m and 0.000297 m³/h.

## Measurement and reproduction

[Raw timings](runs.csv) · [Phase medians and solve quartiles](summary.csv) · [Full accuracy comparisons](accuracy.csv)

The [library benchmark](../README.md#reproduce) ran on a 10-core Apple M2 Pro with Rust 1.95.0 and EPANET 2.3.5. The solve includes preparation, unit conversion and all head, flow and demand arrays in memory. Timing excludes process startup, CLI work, file output, validation and cleanup. Each variant ran once for validation before 15 randomized one-day rounds and five randomized five-day rounds. All samples are included. In particular, the C reference took 25.97 seconds in round 13 of the one-day benchmark, far above its typical time.

Run from the repository root with a local OpenWaterAnalytics/EPANET checkout containing tag `v2.3.5`, CMake, a C compiler, Rust, Python 3 and NumPy. The script changes only the duration in temporary copies of the input.

```sh
work=$(mktemp -d)
bench=benchmarks/performance/ordered
sh "$bench/build.sh" /path/to/EPANET "$work/bin" --serial
python3 "$bench/compare.py" "$work/bin" benchmarks/benchmark.inp "$work/results" --serial --rounds 15 5
```

For a quick single-thread run of the checked-in one-day file, use a temporary copy. The CLI reports file reading, initialization and solving separately.

```sh
work=$(mktemp -d)
git show c00e048:benchmarks/benchmark.inp > "$work/one.inp"
cargo run --release -- run "$work/one.inp"
```
