# Network reduction on benchmark.inp

The input contains 25,742 nodes, 26,683 links and 97 reports. For this network the solver can remove 8,060 dead-end junctions and condense 15,648 intermediate junctions along series paths. That leaves **2,026 of 25,734 unknown heads** in the reduced matrix.

## Where the savings come from

For each report, fixed downstream demand determines the flow into a dead-end branch. The solver sums the linearized head drops along each path, accounting for withdrawals at intermediate junctions, and solves for the retained heads.

The [ordered solver](performance/ordered/serial/README.md) updates path flows from the incoming flow and cumulative withdrawals. The first undamped iteration establishes each branch flow. All original links contribute to the convergence checks. Interior and branch heads are recovered after convergence. The independent-report mode still shares the full first factorization and reconstructs heads at every iteration.

This branch tries reduction for extended simulations with at least 256 unknown junction heads. It keeps the full system if fewer than half of the unknowns can be eliminated. The optimization requires fixed demands, reservoirs, ordinary pipes or throttle valves, and no active emitters, tanks, controls, rules, disabled nodes, check valves or temporary closures. Closed links retain their finite resistance and both endpoints. Single-step solves continue to use the full matrix.

## Performance

The baseline is `perf-opt-simd` at `b5aa443`. Both versions used the same unchanged input and Rust 1.95.0 release profile on Apple Silicon. Times are medians of 15 runs per version after two warm-ups. The order of the two executables alternated on each run.

| Measurement | SIMD baseline | With reduction | Speedup |
| --- | ---: | ---: | ---: |
| Sequential CLI | 229.04 ms | 142.30 ms | 1.61× |
| Parallel CLI | 68.84 ms | 59.68 ms | 1.15× |
| Sequential hydraulic solve | 199.35 ms | 113.77 ms | 1.75× |
| Parallel hydraulic solve | 38.30 ms | 28.92 ms | 1.32× |

CLI times include process startup, parsing, initialization, solving and cleanup. The commands below omit output serialization. Separate Rust API timings cover `solve_hydraulics` after `initialize_hydraulics`, including reduction planning and result collection. Parallel runs used the default Rayon pool.

Median peak resident memory over seven CLI runs increased from 100.3 to 101.3 MiB sequentially and from 176.0 to 188.7 MiB in parallel. Each worker needs space for demand totals, partial head drops and the reduced matrix.

## Numerical comparison

Each mode was compared against its own baseline because sequential runs start each step from the previous result, while independent parallel steps start from the time-zero result. The comparison used all 7,582,199 double-precision values per mode. It measures agreement with the SIMD implementation. It does not establish accuracy against field observations.

| Output | Sequential max absolute difference | Parallel max absolute difference | Sequential RMSE | Parallel RMSE |
| --- | ---: | ---: | ---: | ---: |
| Head (m) | 1.3963e-6 | 1.7268e-6 | 2.6982e-7 | 2.7551e-7 |
| Flow (m³/h) | 2.4005e-4 | 2.6991e-4 | 5.7868e-6 | 6.0232e-6 |
| Demand (m³/h) | 0 | 0 | 0 | 0 |

All values were finite. No difference exceeded the validator's default tolerance of `0.01 + 0.001 × max(|a|, |b|)`. The maximum absolute junction imbalance (inflow minus outflow minus demand) fell from 9.84e-6 to 3.32e-6 m³/h sequentially and from 7.73e-6 to 5.59e-6 m³/h in parallel.

## Repeating the checks

Run the following commands on each branch for the CLI comparison.

```sh
cargo build --release --locked
target/release/epanet-rs run benchmarks/benchmark.inp --quiet
target/release/epanet-rs run benchmarks/benchmark.inp --quiet --parallel
```

On this branch the optional benchmark test compares both modes with full single-step solves. It checks every report against absolute limits of 0.00001 m for heads and 0.001 m³/h for flows, and requires identical demands.

```sh
cargo test --release --locked --test network_reduction_test benchmark_against_full_system -- --ignored --nocapture
```
