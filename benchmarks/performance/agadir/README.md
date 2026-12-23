# Agadir1 hydraulic performance

On the original 24-hour input, the ordered single-thread solve fell from **706.40 ms to 542.00 ms**. This saved 23.3% of solve time and 21.1% of total time. The new solve was 2.57× as fast as EPANET 2.3.5. The solver computed all 97 reports in sequence, starting each step from the previous solution.

[Phase medians and solve quartiles](summary.csv) · [Raw timings](runs.csv) · [Numerical comparisons](accuracy.csv)

## Timings in milliseconds

| Version | Read | Initialize | Solve | Total |
| --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5 | 78.86 | 25.11 | 1,393.31 | 1,499.05 |
| Original Rust (371c13b) | 53.09 | 19.24 | 706.40 | 778.12 |
| Pressure valves (79f96f0) | 53.52 | 19.44 | 616.13 | 689.28 |
| Column updates (4ebb289) | 53.46 | 18.14 | 542.00 | 613.83 |
| Independent, before | 55.09 | 19.20 | 72.08 | 146.04 |
| Independent, after | 50.67 | 18.26 | 51.05 | 121.29 |

1. **Pressure valves** saved 12.8% of the original solve time. The 15 pressure-reducing valves need flow balances at only 15 junctions. The solver now prepares their 34 incident link contributions once, then adds them in the original order at each iteration. This change produced identical results.
2. **Sparse column updates** saved another 12.0% relative to the valve change. Each Cholesky pivot updates a known set of later entries. The solver now records those locations during initialization and reuses them. It keeps the original row traversal for steady-state problems, small systems and factors where the new table would exceed two indices per factor entry.

The one-day reference input from 371c13b also ran in the same experiment. Its single-thread median went from 94.62 to 88.45 ms. Both measurements use the checked-in one-day schedule.

## Numerical checks

The updated ordered solve passed both the CLI's strict validation and a double-precision comparison to EPANET 2.3.5. The latter covered 3,582,792 heads, 4,397,301 flows and 3,581,337 junction demands. The comparison excludes reservoir demands because their definitions differ. The C toolkit returned warning 6 for negative pressure and completed the simulation.

| Maximum absolute difference | Head (m) | Flow (L/s) | Demand (L/s) |
| --- | ---: | ---: | ---: |
| Ordered vs EPANET | 0.001511 | 0.001639 | 0 |
| Ordered vs original Rust | 0.00000210 | 0.00000588 | 0 |
| Independent vs EPANET | 0.002433 | 0.038154 | 0 |

**Model warning.** Both libraries predict negative pressure at junctions with positive demand throughout the day. In EPANET 2.3.5 the count ranges from 10,685 to 15,523 per report, with a minimum pressure head of -60.79 m. The original and updated Rust solvers both give a range of 10,684 to 15,522. These counts use hydraulic head minus junction elevation. Agreement between solvers does not establish that the specified demands can be supplied.

The 24-value demand patterns advance every 15 minutes and repeat every six hours. Independent mode starts from the time-zero solution, solves the next 24 reports and copies 72 repeated reports. Before and after optimization, 324 flows fell outside the strict tolerance of 0.01 + 0.001 × max(|a|, |b|) against EPANET. All passed the workflow's looser 0.1 + 0.01 × max(|a|, |b|) check. Use the ordered solve for strict comparisons.

The [OWA example suite](../examples/README.md) retained its 50 passes and six known failures. All 56 returned the same double-precision hydraulic results as 371c13b. The five-day reduction check also passed in both modes.

## Measurement method

The input has 36,921 junctions, 15 reservoirs and 45,333 links. Its valves rule out the existing passive network reduction. The original file stays outside this repository. The data files call this input agadir.inp and the original one-day benchmark bench.inp.

- Input SHA-256 for Agadir1 is fcbb21b00cfef4ec63f8f2cbe1cdaa283d88aa6417a62b9762eb4fa7b1899efa.
- Release builds used Rust 1.95.0 and Apple Clang 17.0.0 on an Apple M2 Pro with macOS 26.5. Independent mode used 10 Rayon workers.
- The [timing drivers](../README.md#how-the-timings-were-measured) collected hydraulic arrays in memory. The C driver used its raw report option to retain complete results with warnings. CLI startup, validation, serialization and writing output files were excluded.
- Each version had an untimed warm-up and 11 timed runs. Each round shuffled versions using a fixed seed (273) and launched one fresh process at a time. Totals are medians of per-run sums.

To repeat the ordered measurements locally, supply the location of the original INP file and a local checkout of OpenWaterAnalytics/EPANET containing tag v2.3.5. Run the following from the repository root. The command for each binary prints read, initialization and solve time in nanoseconds followed by network dimensions. The recorded experiment randomized the order of the individual runs.

```sh
input=/absolute/path/to/Agadir1.inp
epanet=/absolute/path/to/EPANET
bench=benchmarks/performance
work=$(mktemp -d)
sh "$bench/build-c.sh" "$epanet" "$work/ref"
for revision in 371c13b 79f96f0 4ebb289; do
    src="$work/$revision"
    mkdir "$src"
    git archive "$revision" Cargo.lock Cargo.toml src | tar -xf - -C "$src"
    touch "$src/src/lib.rs"
    sh "$bench/build-rs.sh" "$src" "$work/target" "$work/$revision-bin" --cfg ordered
    grep -Fq "$revision/src/lib.rs" "$work/target/release/libepanet_rs.d" || exit 1
done
(
    cd "$work" || exit 1
    ./ref/epanet-bench "$input" --raw
    ./371c13b-bin "$input"
    ./79f96f0-bin "$input"
    ./4ebb289-bin "$input"
    RAYON_NUM_THREADS=10 ./4ebb289-bin "$input" --parallel
)
```
