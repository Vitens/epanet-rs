# Hydraulic performance on the OWA example networks

[Three-page report](../../../output/pdf/EPANET-RS-example-networks.pdf) · [Per-file timings and ratios](summary.csv) · [Workflow validation](validation.csv) · [Full-precision checks](accuracy.csv) · [Round medians](runs.csv)

EPANET-RS at `49a15bb` solved all 56 files faster than the original Rust version (`45f6740`). All 438,941 head, flow and demand values matched both earlier Rust revisions exactly. The local run of [validate.yml](../../../.github/workflows/validate.yml) passed 50 files with six known failures, zero unexpected failures and zero timeouts. The summaries below use only the 50 passing files. Every file, including the six failures, has timing and accuracy records.

## Which networks benefit?

Each ratio divides the reference median by the current Rust median for the same file. Values above 1× favor current Rust. Group results are medians of file ratios, with equal weight per file. The two tables partition the same 50 files in different ways.

| Nodes | Files | Faster solves than EPANET | Solve vs EPANET | Solve vs original Rust | Total vs EPANET |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2–19 | 38 | 10 | 0.69× | 1.48× | 10.15× |
| 20–99 | 8 | 6 | 1.23× | 1.41× | 6.83× |
| 1,000 or more | 4 | 4 | 1.59× | 1.81× | 2.09× |
| All passing | 50 | 20 | 0.82× | 1.48× | 10.01× |

| Simulation | Files | Faster solves than EPANET | Solve vs EPANET | Solve vs original Rust | Total vs EPANET |
| --- | ---: | ---: | ---: | ---: | ---: |
| Steady state | 40 | 12 | 0.69× | 1.43× | 10.15× |
| Extended period | 10 | 8 | 1.25× | 2.25× | 6.30× |

- **Small inputs.** Below 20 nodes, the median paired difference was 1.71 µs in EPANET's favor. The two solvers spent considerably more time on input and setup. EPANET-RS had lower combined read, initialization and solve time on every passing file. EPANET still formats some report text during setup with output directed to `/dev/null`. The large total ratios reflect library overhead on this Mac.
- **Large inputs.** The largest example, `57460.inp`, took 61.03 ms to solve in Rust and 123.15 ms in EPANET. EPANET also spent 7.15 seconds initializing, which explains most of the 64.70× total ratio. There are no examples with 100–999 nodes, so this suite cannot pinpoint a crossover size.
- **The latest three changes.** The median solve ratio against `c00e048` was 1.00×. The [reduction gate](../../../src/solver/plan.rs) requires an extended simulation and at least 256 unknown heads. All seven large examples are steady state and the 12 extended examples have at most 92 junctions. None can use reduced paths or ordered workers. The [6.60× solve speedup on benchmark.inp](../ordered/serial/README.md) applies to a different workload. A separate check found the default one-thread and four-worker APIs returned identical values across this suite.

## Validation

The workflow's release CLI used upstream EPANET [610d4eb](https://github.com/OpenWaterAnalytics/EPANET/commit/610d4ebfb2cbdae1bd36333e8b844278de20449a) and the [56 example files at 4f0ceb2](https://github.com/OpenWaterAnalytics/epanet-example-networks/tree/4f0ceb2641c35adece59145881f10232c40c26b7). Each file ran with a 120-second limit, relative tolerance 0.01 and absolute tolerance 0.1. All six exceptions were already on the [ignore list](../../../.github/validate-ignore.list). No files were removed before running the checks.

| Input | Workflow result |
| --- | --- |
| `exnet-3.inp` | 1 flow outside tolerance |
| `exnet-3H.inp` | 145 heads and 336 flows outside tolerance |
| `wolf-3.inp` | 5 flows outside tolerance |
| `2fcvs.inp` | 1 flow outside tolerance |
| `net3-bio.inp`, `Net3-NH2CL.inp` | The validator indexed past the single averaged report returned by EPANET. |

The benchmark separately compared double-precision hydraulic arrays against **EPANET 2.3.5** (the release in the earlier report). It checked every head, flow and junction demand using the workflow rule `|a-b| <= 0.1 + 0.01 × max(|a|, |b|)`. Fixed-head demands have different semantics and were compared only between Rust versions. The same 50 files passed. The two Net3 inputs are byte-identical. Both request an average starting at hour 312. The library comparison collects 361 raw hourly snapshots from hour zero on both sides, and found 3,349 out-of-tolerance flows per file. These differences also occur in the original Rust version. The timing of tank controls merits separate investigation.

## Timing method

The [library timers](../README.md#how-the-timings-were-measured) separate input reading, initialization and hydraulic solving with heads, flows and demands retained in memory. All four builds used one thread and the unmodified INP files. Rust ran with `skip_timesteps = false` as in validation. The C driver advances through intermediate hydraulic events, collecting only at report times. Timing excludes process startup, CLI work, water quality, result files, validation and cleanup. macOS timing uses the high-resolution uptime clock for microsecond solves.

Each file and version first ran once for numerical checks and warm-up. Eleven randomized rounds then ran one process at a time. Each process for files under 1,000 nodes performed another warm-up followed by 15 fresh simulations. The larger files used one simulation per process. This yielded 32,648 timed simulations and 2,464 round records. The CSV stores the median of each phase and the median of the per-simulation sums in nanoseconds for each round. The summary gives medians and solve quartiles across rounds in microseconds. Small differences near 1× can reflect timing noise.

The C toolkit returned warnings on 13 inputs, including 10 that passed. These runs delivered complete results and are marked in the data. A mask of 8, 16 or 32 indicates EPANET warning 4, 5 or 6 respectively. Warnings can trigger additional connectivity checks. Among the 40 passing files without warnings, median solve speedup against EPANET was 0.69×.

## Reproduce

The measurements used an Apple M2 Pro, macOS 26.5, Rust 1.95.0 and Apple Clang 17.0.0. Run from this repository's root with CMake, Git, Rust and Python 3 with NumPy. Check out the tested Rust revision for the validation CLI if the solver has changed. The benchmark build script uses pinned Git archives.

```sh
work=$(mktemp -d)
bench=benchmarks/performance/examples
git clone https://github.com/OpenWaterAnalytics/epanet-example-networks.git "$work/networks"
git -C "$work/networks" checkout --detach 4f0ceb2641c35adece59145881f10232c40c26b7
git clone https://github.com/OpenWaterAnalytics/EPANET.git "$work/epanet"
git -C "$work/epanet" checkout --detach 610d4ebfb2cbdae1bd36333e8b844278de20449a
cmake -S "$work/epanet" -B "$work/epanet/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/epanet/build" --config Release
cargo build --release --locked
mkdir "$work/data"
python3 -B "$bench/validate.py" "$work/networks" "$work/epanet/build/bin/runepanet" --output "$work/data/validation.csv"
sh "$bench/build.sh" "$work/epanet" "$work/bin"
python3 -B "$bench/measure.py" "$work/bin" "$work/networks" "$work/data"
python3 -B "$bench/summarize.py" "$work/data"
```

To regenerate the reference PDF from the committed results, run `python3 -B benchmarks/performance/examples/report.py` with ReportLab installed.
