# Ordered hydraulic solves on `benchmark.inp`

These measurements cover revisions through `2e7d921`. The [single-thread follow-up](serial/README.md) benchmarks three subsequent changes to the default solver and compares them with the four-worker mode.

The custom solver took **78.45 ms** for one day with four CPU workers. The previous sequential solver took **155.66 ms**. Both advanced through all 97 reports in time order. Every reported head, flow and demand matched exactly.

The 100 ms goal applies to the **solve**. With four workers, reading took 19.61 ms and initialization took 9.38 ms. The median for all three phases together was **108.17 ms**. On one CPU thread the new solver took **127.95 ms** to solve.

![One-day medians by worker count, with a dashed line at 100 ms](workers.svg)

Four workers gave the lowest median on this M2 Pro. Five were close at 79.31 ms. Their middle 50% ranges overlap. Two workers already reached 92.10 ms, while ten took 111.18 ms. Each iteration has two points where the workers have to finish before the solver can continue. Assembly of the retained matrix and its factorization still run serially.

## Performance by commit

These are medians in milliseconds. Each saving is relative to the preceding Rust step in the same column. The series uses five workers for the last step because this count was measured on both durations. The chart shows the additional one-day trials.

| Revision | Change | 1 day, 97 reports | Saved | 5 days, 481 reports | Saved |
| --- | --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5 | C toolkit with in-memory results | 586.37 | | 2,936.60 | |
| `9fe5ff6` | Previous custom solver | 155.66 | | 758.72 | |
| `f373665` | Reuse pattern multipliers across junctions | 149.56 | 3.9% | 717.83 | 5.4% |
| `4765eaa` | Group paths, prepare pipe coefficients and combine head recovery with flow updates | 128.52 | 14.1% | 605.04 | 15.7% |
| `2e7d921` | Share work inside each hydraulic iteration across five workers | **79.31** | **38.3%** | **360.38** | **40.4%** |

The five-worker solve ran 1.96× as fast as the previous Rust solver for one day and 2.11× as fast for five days. Compared with EPANET 2.3.5, the ratios were 7.39× and 8.15×.

[All phase medians and solve quartiles](summary.csv) · [Raw timings](runs.csv) · [Numerical comparisons](accuracy.csv)

## Why split the network within a timestep?

The [original profile](profile.csv) covered 238 Newton iterations across 97 reports. In 11 instrumented runs, evaluating link coefficients took a median 49.19 ms. Recovering heads took 17.14 ms and updating flows took 17.44 ms. The custom linear solve accounted for 20.06 ms. This made the work on individual pipes and paths the largest opportunity.

The solver groups complete paths with their attached branches. Each worker evaluates pipe coefficients and reduces the head loss along its paths. The original custom solver then solves for the 2,026 retained junction heads. Workers use these heads to reconstruct the interior and branch heads and update flows. The next timestep starts from the previous converged solution.

The default `solve_hydraulics(false)` uses the new layout on one thread. Use `solve_hydraulics_ordered(4)` or `--ordered-threads 4` to share the work. The thread count is capped by available CPUs and the number of path groups. The [network reduction criteria](../../reduction.md) still apply. The optimization requires complete report intervals from time zero, at least one retained path, timestep skipping enabled, and no water quality or debug logging. Unsupported networks, including those with tanks or controls, use the standard sequential solver. If the reduced solve fails, that solver retries from the original state.

## Numerical agreement

A byte comparison of the full-precision report arrays with `9fe5ff6` passed for four and five workers on both durations. This covers 45,180,526 values per worker count. Block sums for the convergence test are combined in a fixed order. The order differs from the original link loop, so other networks close to a convergence threshold may see rounding differences.

All ordered results passed the EPANET comparison. The largest absolute differences across the two durations were **0.0000163 m** in head and **0.00236 m³/h** in flow. Junction demands matched exactly. The comparison uses the [existing tolerance and reservoir convention](../README.md#numerical-agreement), with eight reservoir demands omitted only when comparing to C.

The existing `--parallel` mode took 37.67 ms for one day and 59.49 ms for five. It starts independent reports from the time-zero solution and can reuse a repeated pattern cycle. That changes the comparison. On the one-day input, 57,207 of 2,588,251 flows (2.21%) fell outside the EPANET tolerance. The ordered modes had zero failures.

## Would a GPU help?

For this network on the M2 Pro, keep the coefficient calculations on the CPU. The [Metal experiment](metal/README.md) measured **39.31 ms** for 238 synchronized evaluations on synthetic single-precision inputs. The copy-only control took **39.11 ms**. Waiting after every submission used almost the same time with or without the pipe equations. The test excluded the sparse solve and precision conversion. The local Metal compiler rejected double precision.

Batching 32 independent evaluations at a time reduced the total to 2.78 ms. Each Newton iteration depends on the preceding flow update, which prevents this batching within one ordered simulation. Independent scenario ensembles would be a more promising GPU experiment. The [source](metal/metal.m) and [timings](metal/metal-results.txt) cover this microbenchmark only.

## Reproduce

The machine was a 10-core Apple M2 Pro with 16 GB of RAM running macOS 26.5. Builds used Rust 1.95.0 with the locked release profile and Apple Clang 17 for EPANET 2.3.5. The benchmark has 25,742 nodes and 26,683 links. The checked-in input runs for one day. The five-day input changes only `Duration`.

For a quick one-day run from the repository root, even if the working file has a different duration, use a temporary copy.

```sh
work=$(mktemp -d)
git show 9fe5ff6:benchmarks/benchmark.inp > "$work/one.inp"
cargo run --release -- run "$work/one.inp" --ordered-threads 4
```

For the full comparison, use a local checkout of OpenWaterAnalytics/EPANET containing tag `v2.3.5`, CMake, a C compiler, Rust, Python 3 and NumPy.

```sh
work=$(mktemp -d)
bench=benchmarks/performance/ordered
sh "$bench/build.sh" /path/to/EPANET "$work/bin"
python3 "$bench/compare.py" "$work/bin" benchmarks/benchmark.inp "$work/data"
```

Both [Rust](../rs.rs) and [C](../epanet.c) library drivers time reading, initialization and solving separately. The solve includes thread pool creation when used, preparation, result allocation, unit conversion and storage of all reports in memory. It excludes process startup, CLI output, serialization, validation and cleanup. The input was warm in the filesystem cache. Each variant ran once for validation and warm-up. Each timed round ran fresh processes one at a time in randomized order, with nine rounds for one day and five for five days. The total is the median of each run's three-phase sum.
