# Hydraulic performance on `benchmark.inp`

The [commit-by-commit guide](commit-guide.md) explains the solver changes through `6263591`, with links to the source and a file inventory for each revision. The [illustrated PDF](../../output/pdf/EPANET-RS-commit-guide.pdf) includes a clickable commit index.

[Eight-page performance report](../../output/pdf/EPANET-RS-performance.pdf) · [Single-thread results](ordered/serial/README.md) · [Worker counts and GPU experiment](ordered/README.md)

The [Agadir1 study](agadir/README.md) covers two later improvements for large networks with pressure valves. Ordered solve time fell from 706.40 to 542.00 ms, with all reports inside the strict EPANET tolerance.

The [OWA example suite](examples/README.md) tests how these results carry over to 56 other inputs. On the 50 passing files, the median solve speedup was **1.48× over the original Rust solver** and **0.82× against EPANET 2.3.5**. The [example-network report](../../output/pdf/EPANET-RS-example-networks.pdf) separates steady-state and extended simulations.

On the latest one-day benchmark (`03282bb`), EPANET-RS solved all 97 reports in time order. Median solve time was **89.98 ms on one thread** and **77.20 ms with four workers**. Including reading and initialization, the single-thread median was **120.32 ms**. Both modes returned identical values and passed the numerical comparison with EPANET.

Pages 1–2 show the latest changes. Page 3 covers the earlier worker study and GPU experiment. Pages 4–7 cover the original series below, which used independent reports for parallel runs. Page 8 explains the timing and accuracy checks.

## Original study, steps 00–12

[Per-step medians and quartiles](data/summary.csv) · [Raw timings](data/runs.csv) · [Numerical comparisons](data/accuracy.csv)

The one-day simulation is the clearest comparison because all variants solve 97 hydraulic reports. With results kept in memory, EPANET 2.3.5 took **591.14 ms** to solve. At step 12, EPANET-RS took **159.36 ms sequentially** and **38.74 ms in parallel**. Compared with step 00, the sequential and parallel solves were 5.34× and 5.70× as fast.

Sequential results agreed with EPANET within the validation tolerance. In parallel, 2.21% of one-day flow values exceeded it. This difference was already present at step 00. See [numerical agreement](#numerical-agreement) before interpreting the parallel timings.

## Follow the changes

Start at `45f6740` (step 00). Each row measures the change from the preceding commit in the indicated phase. Positive percentages mean less time spent in that phase. Small changes may be timing noise, especially for code paths the commit left unchanged.

| Step | Commit | Change | Phase | 1 day, seq. | 1 day, par. | 5 days, seq. | 5 days, par. |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| 01 | `5e9dd3a` | Reduce allocations and hash lookups while parsing INP records | Read | +8.9% | +5.0% | +9.4% | +8.4% |
| 02 | `ca2bb9f` | Build the sparse matrix in column order | Init | +33.7% | +31.9% | +34.8% | +34.1% |
| 03 | `03d4034` | Reuse the Cholesky traversal and combine factorization with forward substitution | Solve | +33.0% | +30.9% | +32.6% | +27.8% |
| 04 | `757cc31` | Prepare link coefficients and matrix indices once per simulation | Solve | +34.5% | +38.3% | +34.9% | +40.8% |
| 05 | `5977ff5` | Reuse work buffers and write scaled values directly to result rows | Solve | +8.2% | +17.6% | +6.2% | +21.8% |
| 06 | `0e361c6` | Share the initial factorization across independent reports | Solve | −0.7% | +8.6% | +0.6% | +12.3% |
| 07 | `bce129d` | Reuse reports when all demand and supply patterns repeat | Solve | −0.3% | +0.4% | +0.2% | +72.2% |
| 08 | `1f5cd4d` | Group Darcy–Weisbach pipes by flow regime for SIMD | Solve | +15.4% | +11.5% | +15.6% | +6.3% |
| 09 | `995f132` | Simplify sparse rows with one predecessor | Solve | +5.3% | +3.9% | +5.6% | +6.1% |
| 10 | `528b0d7` | Use SIMD to solve two independent reports together | Solve | +0.7% | +17.6% | −0.5% | +15.7% |
| 11 | `886632b` | Remove dead ends and restore branch heads | Solve | +2.5% | −12.4% | +5.8% | −10.1% |
| 12 | `a3ef300` | Condense series paths and recover interior heads | Solve | +41.3% | +31.6% | +41.3% | +28.1% |

The trees at steps 07, 10 and 12 match `perf-opt` (`db5ff6b`), `perf-opt-simd` (`b5aa443`) and `perf-opt-reduction` (`33d7868`) respectively. Run `git show 03d4034`, for example, to review one change. The [commit list](commits.txt) pins the full revisions.

- **Reading and initialization** happen before the execution mode is passed to the solver. Differences between the two columns at these stages reflect run-to-run variation. For example, step 01 reduced the sequential median read time from 23.57 ms to 21.46 ms. Total one-day time still rose slightly in that sample.
- **Repeated patterns** explain why the five-day parallel result is so fast. After time zero there are 480 report intervals. From step 07 onward, the parallel solver computes the first 96 and copies the next 384. The sequential solvers advance through all 481 reports.
- **Network reduction** took the matrix from 25,734 unknown heads to 17,674 in step 11 and 2,026 in step 12. The one-day parallel solve went from 50.40 ms to 56.65 ms, then to 38.74 ms. The two steps together saved 23.1% relative to step 10. The [reduction notes](../reduction.md) describe eligibility and reconstruction. Their earlier CLI timings come from a different experiment.

## How the timings were measured

Both [EPANET](epanet.c) and [EPANET-RS](rs.rs) use library calls. Timing excludes process startup, the command-line applications, water quality, writing results, validation and cleanup. The input file was warm in the filesystem cache. Reading therefore measures parsing and network construction as well as file access.

| Phase | EPANET 2.3.5 | EPANET-RS |
| --- | --- | --- |
| Read | `EN_open` with report output directed to `/dev/null` | `Simulation::from_file` |
| Init | `EN_openH`, then `EN_initH(EN_NOSAVE)` | `initialize_hydraulics` |
| Solve | `EN_runH` and `EN_nextH`, with bulk getters at each report | `solve_hydraulics(false)` or `solve_hydraulics(true)`, including per-run preparation |

Both timed solves allocate and retain all heads, flows and demands as doubles. An additional EPANET control skips result allocation and the getters. That reduced its one-day solve time to 546.84 ms. The primary comparison uses EPANET **with** collection because EPANET-RS always returns those arrays.

The machine was an Apple M2 Pro with 10 cores, 16 GB of RAM and macOS 26.5. EPANET used the upstream `v2.3.5` tag (`444725f`), CMake Release and Apple Clang 17.0.0. EPANET-RS used Rust 1.95.0, the locked release profile and 10 Rayon workers in parallel mode. These numbers apply to this network, machine and build setup.

Each duration included one untimed validation run per variant, followed by nine one-day or five five-day rounds. Each round launched 28 fresh processes in randomized order, one at a time. This produced 392 timed runs. The input has 25,742 nodes and 26,683 links, with hydraulic and report steps of 15 minutes. Only the duration changed.

The [summary](data/summary.csv) reports medians in milliseconds and the 25th and 75th percentiles of solve time. Each total is the median of the per-run sums. Savings are `100 × (1 − current median / previous median)`. The speed ratio is `EPANET solve median / variant solve median`. The [raw data](data/runs.csv) records nanoseconds and execution order.

## Numerical agreement

The untimed runs compared all reports to EPANET and to the corresponding EPANET-RS mode at step 00. The [accuracy file](data/accuracy.csv) gives counts, maximum absolute errors, root mean square errors and values outside `0.01 + 0.001 × max(|a|, |b|)`. Units are metres for head and m³/h for flow and demand. The comparison uses the verified node and link order of this benchmark. EPANET defines reservoir demand differently, so the cross-library comparison omits those eight demand columns.

All values were finite. All steps agreed with their own step 00 mode within tolerance. Against EPANET, all heads and junction demands passed in both modes. All sequential flows passed. The largest one-day sequential flow difference at step 12 was 0.00236 m³/h.

Sequential simulations start each step from the previous result. Parallel simulations start the independent reports from the time-zero solution. The one-day parallel flow comparison to EPANET had 57,209 values outside tolerance before optimization and 57,207 of 2,588,251 at step 12. The five-day comparison had 286,054 before and 286,040 of 12,834,523 after. The maximum absolute parallel flow difference was 1.02702 m³/h.

## Reproduce the comparison

Use a POSIX shell, CMake, a C compiler, Rust, Python 3 and NumPy. Both Git repositories need to contain the pinned commits. From this repository's root, substitute the path to a local checkout of OpenWaterAnalytics/EPANET.

```sh
work=$(mktemp -d)
sh benchmarks/performance/build-all.sh /path/to/EPANET "$work/bin"
python3 benchmarks/performance/measure.py "$work/bin" benchmarks/benchmark.inp "$work/data"
python3 benchmarks/performance/summary.py "$work/data"
```

The build script archives each revision in the temporary directory and checks which source Cargo compiled. The measurement script creates one-day and five-day copies without editing the input. It is specific to this benchmark's dimensions, element order and schedule. The recorded SHA-256 digests are below.

| Duration | Input SHA-256 |
| --- | --- |
| 1 day | `9949998b3891a0d14beb26f567ab4831daecf30118250b1d3a890c9528d0125c` |
| 5 days | `c0fa9923e0bc009dcd1aca29e2a245921383f0b66786257ae82b40a82c65ddd7` |

To regenerate the reference PDF from the **committed** measurements, use `python3 -B benchmarks/performance/report.py` with ReportLab installed. It uses the original data and both follow-up studies under `ordered/` and `ordered/serial/`. Use the summary script above to analyze fresh results separately.

The optional regression test also checks the reduced network against full single-step solves for the duration in the local input.

```sh
cargo test --release --locked --test network_reduction_test benchmark_against_full_system -- --ignored --nocapture
```
