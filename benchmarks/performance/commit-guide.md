# EPANET-RS performance changes, commit by commit

On `benchmark.inp`, the solver can calculate 25,734 unknown heads by solving for just 2,026 and recovering the rest. The valves on `Agadir1.inp` prevent that reduction. There, two changes to the full system cut solve time by 23.3%. This guide explains how the solver decides which approach to use.

<!-- PDF navigation -->

[PDF edition](../../output/pdf/EPANET-RS-commit-guide.pdf) · [Commit index](#commit-index) · [Full file lists](#files-changed-in-each-commit)

<!-- end navigation -->

## Where the time went

| Study and workload | Start | End | Solve time (ms) | Time saved |
| --- | --- | --- | ---: | ---: |
| A · Original sequence, one thread | 45f6740 | a3ef300 | 850.59 → 159.36 | 81.3% |
| B · Ordered, one to four workers | 9fe5ff6 | 2e7d921 | 155.66 → 78.45 | 49.6% |
| C · Ordered, one thread | c00e048 | 03282bb | 125.85 → 89.98 | 28.5% |
| D · Agadir1, one thread | 371c13b | 4ebb289 | 706.40 → 542.00 | 23.3% |

Each row compares medians from one experiment. A, B and C use the same one-day benchmark with 97 reports. B combines code changes with extra workers. C measures the subsequent changes on one thread. D uses the original 24-hour Agadir1 input. The references were measured again in each study, so these percentages cannot be added.

## How to read the branch

| Question | Where to start | PDF pages |
| --- | --- | ---: |
| Which code runs for my network? | Execution modes and eligibility | 2 |
| What did the baseline already do? | Viscosity, link inputs, reading and setup | 3 |
| What work can the solver reuse? | Matrix structure, state, reports and SIMD | 4–6 |
| How can it solve fewer junction heads? | Branches, paths and a worked example | 7 |
| How do the two parallel modes differ? | Preparation, workers and the GPU test | 8–9 |
| How did one thread get below 100 ms? | Continuity, gradients and numerical checks | 10–11 |
| Why does Agadir1 behave differently? | Valve balances, column updates and results | 12–13 |
| Where is a particular change? | Complete chronological index | 14 |

**Scope.** This guide follows the 29 commits on `codex/perf-ordered` after `master` at `20fd402`, ending at `6263591`. Two commits establish the baseline. Steps 01–27 then follow Git history, including the benchmark and documentation commits. To inspect any exact patch locally, run `git show 79f96f0` with the hash of interest.

---

# Which solver runs for a given network?

Start in [src/simulation.rs](../../src/simulation.rs) at `Simulation::solve_series`. The network describes the model. The solver holds the matrix layout. A state holds changing heads, flows, demands and device settings. This separation existed before the first performance commit.

## One report can take several iterations

<!-- diagram:iteration -->

```text
Set demands   →   Linearize links   →   Solve for heads   →   Update flows
                         ↑                                          │
                         └──────── Repeat until converged ──────────┘
```

<!-- end diagram -->

At a given time, demand patterns and controls set the boundary conditions. A Newton iteration approximates each pipe's head loss by a straight line near its present flow. The resulting simultaneous equations give new junction heads. These heads determine new flows. The solver repeats until the changes meet the convergence criteria.

| API or CLI request | Starting point for the next report | Where work can overlap |
| --- | --- | --- |
| `solve_hydraulics(false)` | Previous solution | Calling thread on the benchmark |
| `--ordered-threads 4` | Previous solution | Up to four workers on paths within one iteration |
| `--parallel` | Converged time-zero solution | Different reports, sometimes two per SIMD pair |

**Ordered work.** Both of the first two requests try the same specialized path calculation. It needs a reducible network with at least one path, a start at time zero, complete report intervals and timestep skipping enabled. The solver also checks that debug logging and water quality are off. If that calculation fails, the ordinary time loop retries from the original state.

**Independent work.** A tank or a low/high-pressure control forces time-ordered execution. A pressure-regulating valve by itself is a different condition. It prevents passive network reduction, but Agadir1 can still run independent reports. The independent starting point can change the last accepted iterate, even with identical convergence settings.

## When can the solver shrink the network?

[plan.rs](../../src/solver/plan.rs) checks for at least 256 unknown heads and a duration of at least one report interval. [reduction.rs](../../src/solver/reduction.rs) requires demand-driven analysis, a reservoir and passive pipes or throttle valves. It excludes pumps, regulating and check valves, tanks, active emitters, controls, rules, disabled nodes, self-links and temporary closures. Ordinary closed links keep both endpoints.

At the final revision, at least half the unknowns must disappear, the retained system must connect to fixed heads, and any remaining factor must support the custom sparse solve. An individual `HydraulicSolver::solve` call uses the full system.

---

# From an INP file to a matrix

The first two commits establish how the reference revision calculates pipe friction. The first timed changes then target reading and initialization. These are separate costs paid before the hydraulic iterations begin.

<a id="commit-e86a90d"></a>

### PRE · e86a90d · Respect the viscosity option

The Darcy-Weisbach calculation previously used the viscosity of water at 20 °C for every input. The parser now reads `VISCOSITY` and rejects non-positive values. Above 0.001, the value multiplies the reference viscosity. At or below 0.001, it represents an absolute value in the input units. SI values are converted from m²/s to ft²/s internally.

This commit stores the converted value on each pipe. It adds multiplier and absolute-value test networks. A model with a non-default viscosity can therefore give different hydraulic results.

> [src/model/options.rs](../../src/model/options.rs) · `kinematic_viscosity` · [src/io/input.rs](../../src/io/input.rs) · [tests/solver_test.rs](../../tests/solver_test.rs)

<a id="commit-45f6740"></a>

### 00 · 45f6740 · Pass link inputs together

`LinkTrait` now accepts `CoefficientInputs` and `StatusInputs` in place of long positional argument lists. Pipes, pumps and valves receive named fields for the values they need. The solver calculates viscosity once during assembly and passes it with the coefficient inputs, removing the per-pipe copy from the preceding commit.

The benchmark series starts here. The code already supports independent reports, check-valve barriers and reusable symbolic matrix analysis. The one-day sequential solve took **850.59 ms** in study A.

> [src/model/link.rs](../../src/model/link.rs) · `LinkTrait` · [src/solver/assembly.rs](../../src/solver/assembly.rs) · [src/model/pipe.rs](../../src/model/pipe.rs)

<a id="commit-5e9dd3a"></a>

### 01 · 5e9dd3a · Reduce work per input record

A 256 KiB buffer and a simpler splitter handle common ASCII lines. Unusual whitespace still takes the general path. Pattern and demand IDs can borrow input text until storage is necessary. A numeric node index tracks replaced demands. Inserting a node or link now checks for a duplicate in the same map operation.

It skips parsing an omitted disabled flag and avoids uppercasing the usual open-pipe status. Tests cover comments, whitespace and interleaved demand categories. Median **read time fell from 23.57 to 21.46 ms** (8.9%). The total median rose slightly in this sample.

> [src/io/input.rs](../../src/io/input.rs) · `read_inp`, `parse_line` · [src/model/network/mod.rs](../../src/model/network/mod.rs) · `add_node`, `add_link`

<a id="commit-ca2bb9f"></a>

### 02 · ca2bb9f · Build the sparse layout directly

The old code built a temporary numerical matrix from row, column and zero-value triples, then extracted its structure. The new code counts entries in each lower-triangle column, fills the row indices, sorts each column and merges duplicate positions.

Two pipes between the same junctions still contribute separately to one matrix position. Even an isolated unknown keeps its diagonal for recovery. Median **initialization fell from 18.15 to 12.03 ms** (33.7%).

> [src/solver/matrix.rs](../../src/solver/matrix.rs) · `build_sparsity_pattern`, `lower_pattern` · Study A, sequential

---

# Reuse the layout as the numbers change

At each iteration the solver forms a matrix of coefficients and a right-hand side containing known contributions such as demands. Cholesky factorization breaks the matrix into two triangular parts so the solver can find heads by working forward and then backward. The numbers change with flow. The locations of the entries usually stay fixed.

<a id="commit-03d4034"></a>

### 03 · 03d4034 · Record the sparse elimination steps

The baseline used the faer library to order the unknowns and predict extra entries created during elimination. It still built a numerical Cholesky object each iteration and solved a separate right-hand side. The new `LinearSolver` records which entries each row reads and updates. It keeps faer's approximate minimum degree ordering and symbolic analysis.

For sparse factors processed one column at a time (simplicial factors), the custom code advances the forward solve as soon as each row is ready. It stores reciprocal diagonals and writes back substitution results into the right-hand side in the original node order. The numerical factor is still recomputed when flows change.

Grouped-column (supernodal) factors and indices too large for 32 bits stay with faer. The public `symbolic_llt` field now has type `LinearSolver`. Tests check agreement with faer, including a failed pivot followed by a retry. Step 26 adds a second traversal.

> [src/solver/linear.rs](../../src/solver/linear.rs) · `SimplicialPlan` · [src/solver/hydraulicsolver.rs](../../src/solver/hydraulicsolver.rs) · `HydraulicSolver::new`

<a id="commit-757cc31"></a>

### 04 · 757cc31 · Prepare link data once per run

For a pipe or throttle valve between unknown heads, the solver can record two endpoint indices, two diagonal positions and one off-diagonal position. Each iteration now writes contributions to those positions directly. Geometry, relative roughness and viscosity times diameter can also be prepared once. Flow, resistance, status and setting remain live inputs.

The new `SolvePlan` lists unknowns, emitters and tanks. It avoids unnecessary status checks and scans. Fixed-head connections and other devices retain general assembly. The plan is rebuilt at each run because properties can change without a topology change.

> [src/solver/plan.rs](../../src/solver/plan.rs) · `InteriorLink` · [src/solver/assembly.rs](../../src/solver/assembly.rs) · `assemble_prepared`

<a id="commit-5977ff5"></a>

### 05 · 5977ff5 · Reuse state and write each report once

The time loop keeps two states and swaps them on convergence. A worker can reuse its temporary arrays and working state across reports. `PatternPlan` flattens demand categories and reservoir patterns. `write_report` converts results into user units as it writes the destination row, avoiding a collection of intermediate states and a second conversion pass. Errors still surface in report order.

> [src/simulation.rs](../../src/simulation.rs) · [src/solver/state.rs](../../src/solver/state.rs) · [src/solver/result.rs](../../src/solver/result.rs)

| Study A · one day | Sequential solve (ms) | Time saved | Independent solve (ms) |
| --- | ---: | ---: | ---: |
| 02 · Before these changes | 860.44 | — | 224.69 |
| 03 · Sparse traversal | 576.40 | 33.0% | 155.35 |
| 04 · Prepared links | 377.62 | 34.5% | 95.92 |
| 05 · Reusable buffers | 346.57 | 8.2% | 79.05 |

---

# What independent reports can share

An ordered run carries the previous solution forward. An independent run first solves time zero and then gives each later report that same starting state. This makes two kinds of reuse possible. They have different conditions and very different effects on elapsed time.

<!-- diagram:reports -->

```text
Ordered         00:00 → 00:15 → 00:30 → 00:45

Independent     00:00 ┬→ 00:15
                      ├→ 00:30
                      └→ 00:45
```

<!-- end diagram -->

<a id="commit-0e361c6"></a>

### 06 · 0e361c6 · Share the first numerical factor

Suppose the 08:00 and 08:15 reports start with identical flows and pipe settings. With prescribed demand, the slopes of the loss curves are initially identical. The system matrix is therefore the same. Different demands and reservoir heads change the right-hand side. One factorization can serve both reports.

`shared_start` assembles and factors the matrix at the converged time-zero state. Each report builds its own right-hand side and solves against this factor once. After the first update the flows can diverge, so later iterations calculate their own factors. This differs from step 03, which reuses the locations of entries across iterations.

The optimization requires multiple independent reports, demand-driven analysis, only pipes and throttle valves, no active emitters and a successful custom factorization. A failure returns to the ordinary iteration with its existing pivot recovery. The one-day independent median fell **from 79.05 to 72.23 ms** (8.6%).

> [src/solver/hydraulicsolver.rs](../../src/solver/hydraulicsolver.rs) · `shared_start`, `solve_shared_start` · [linear.rs](../../src/solver/linear.rs) · `solve_factored`

<a id="commit-bce129d"></a>

### 07 · bce129d · Copy a complete repeating cycle

The solver finds the first report interval where every declared pattern returns to its starting phase. For each pattern it divides the pattern duration by its greatest common divisor with the report interval. The least common multiple of these counts gives the joint period. A control, rule, zero period or arithmetic overflow disables copying.

Time zero is separate. Reports 1 through the joint period are solved. The solver copies all three result arrays for later repetitions. This works because the input patterns and the starting state repeat together. An ordered run still advances through every step.

| Independent run | Total reports | Solved incl. zero | Copied | Before → after (ms) |
| --- | ---: | ---: | ---: | ---: |
| Benchmark, one day | 97 | 97 | 0 | 72.23 → 71.93 |
| Benchmark, five days | 481 | 97 | 384 | 287.50 → 79.98 |
| Agadir1, one day | 97 | 25 | 72 | Not isolated |

The **72.2%** five-day saving is specific to repetition. The one-day change was 0.4%, with no rows to copy. Agadir1 illustrates why this optimization can apply even when a regulating valve prevents shared factorization.

> [src/simulation.rs](../../src/simulation.rs) · `report_cycle`, `solve_parallel` · [Study A](data/summary.csv)

---

# Two ways to use SIMD

SIMD (single instruction, multiple data) lets a CPU perform the same arithmetic on several numbers at once. Step 08 puts different pipes next to each other. Step 10 puts different reports next to each other. Step 09 simplifies a common sparse matrix row.

<a id="commit-1f5cd4d"></a>

### 08 · 1f5cd4d · Evaluate similar pipes together

Previously each link chose a flow regime in the middle of matrix assembly. On networks with at least 16 links, the plan now identifies eligible Darcy-Weisbach pipes between unknown heads, excluding check valves. Groups of up to 256 evaluations are separated into laminar, transitional, turbulent and closed cases.

The nonlinear calculation handles four similar evaluations together so the compiler can vectorize the arithmetic. Remaining entries use scalar code. The friction approximation is unchanged. The solver still adds each coefficient to the matrix in network order, including contributions from parallel pipes.

> [src/model/pipe.rs](../../src/model/pipe.rs) · `PipeLoss::batch`, `nonlinear_batch` · [src/solver/plan.rs](../../src/solver/plan.rs) · `SolvePlan::new`

<a id="commit-995f132"></a>

### 09 · 995f132 · Shorten the simplest row updates

A row with one earlier entry in the reordered Cholesky factor has no other predecessors to combine. The solver reads that entry, scales it by the earlier reciprocal diagonal, then updates the diagonal and right-hand side immediately. Empty rows skip this step. More complicated rows still use temporary storage.

The count refers to dependencies in the factor. A junction with two pipes need not have two such dependencies. This shortcut remains in the row traversal after step 26.

> [src/solver/linear.rs](../../src/solver/linear.rs) · `SimplicialPlan` at this commit · `RowPlan::solve` at the final revision

<a id="commit-528b0d7"></a>

### 10 · 528b0d7 · Solve independent reports in pairs

A worker uses `Pair([f64; 2])` to carry two values through the same sparse indices. The reports share the first factor, then factor their own numbers side by side. Each report has its own demands, flows, damping and convergence decision. The solver saves each result at its own convergence.

Pairing needs step 06 and at least as many pairs as worker threads. Debug logging, disabled endpoints, temporary closures or nonzero emitter flows rule it out. A lone final report runs separately. If a pair hits a bad pivot or the trial limit, the solver retries the paired portion as individual reports.

> [src/solver/paired.rs](../../src/solver/paired.rs) · `PairedReports::solve_prefix` · [lanes.rs](../../src/solver/lanes.rs) · [src/simulation.rs](../../src/simulation.rs)

| Study A · one day | Sequential (ms) | Independent (ms) | Independent saving |
| --- | ---: | ---: | ---: |
| 07 · Before these changes | 350.02 | 71.93 | — |
| 08 · Pipe batches | 296.01 | 63.66 | 11.5% |
| 09 · Simple rows | 280.30 | 61.17 | 3.9% |
| 10 · Pairs of reports | 278.27 | 50.40 | 17.6% |

The sequential solver cannot use report pairing. The small sequential change at step 10 is consistent with timing variation.

---

# Solving fewer heads on benchmark.inp

A junction can disappear from the simultaneous equations and still appear in every output row. The key question is whether its flow is already determined by conservation of mass once the flow entering a path is known.

<!-- diagram:network -->

```text
     10 L/s       8 L/s       5 L/s
 A ─────────→ B ─────────→ C ─────────→ D
              │            ↓ 3 L/s
              ↓ 2 L/s
              E
```

<!-- end diagram -->

**Example.** A and D connect to the rest of the network. A dead end E draws 2 L/s from B. Junction C draws 3 L/s. If 10 L/s enters the path at A, the A–B, B–C and C–D segments carry 10, 8 and 5 L/s. The B–E branch carries 2 L/s. Only the flow entering at A remains to be determined from the endpoint heads.

<a id="commit-886632b"></a>

### 11 · 886632b · Remove dead ends from the equations

The solver walks inward from each leaf, records its parent and link direction, and adds downstream demands once per report. In the example, B now accounts for the 2 L/s going to E. After solving the remaining system, it walks outward to reconstruct heads from the original pipe equations. A tree supplied by one reservoir can skip the matrix solve entirely.

At this revision, at least a quarter of the unknowns had to disappear. All links still entered the convergence test, and each iteration still reconstructed heads. A failed reduction or unusable pivot leaves the full solver available. Tests compare reconstructed reports with full single-step solves.

> [src/solver/reduction.rs](../../src/solver/reduction.rs) · `Reduction::new`, `prepare`, `solve` · [network_reduction_test.rs](../../tests/network_reduction_test.rs)

<a id="commit-a3ef300"></a>

### 12 · a3ef300 · Combine junctions along a series path

After E is removed, B and C each have two remaining connections. The solver walks between retained endpoints and sums the linearized head drops, including withdrawals and link directions. It solves one relation between A and D. Running totals along the path recover B and C, then the branch calculation recovers E.

The combined reduction must now remove at least half the unknowns. The algorithm keeps each pipe's own loss law and supports parallel paths and paths returning to one anchor. In independent mode the shared first iteration still uses the full matrix. Step 20 later changes when the ordered solver recovers the missing heads.

> [src/solver/reduction.rs](../../src/solver/reduction.rs) · `Path`, `Segment` · [Reduction notes](../reduction.md)

| Study A · one day | Unknown heads | Sequential (ms) | Independent (ms) |
| --- | ---: | ---: | ---: |
| 10 · Full network | 25,734 | 278.27 | 50.40 |
| 11 · Remove 8,060 dead ends | 17,674 | 271.39 | 56.65 |
| 12 · Remove 15,648 path interiors | 2,026 | 159.36 | 38.74 |

Step 11 alone cost **12.4% more** in independent mode. Step 12 saved **41.3%** sequentially and **31.6%** independently against step 11. Step 11 introduced the first small rounding differences from the original Rust results. Both steps passed the tolerance check against their original mode.

---

# Measuring the work that remains

Once the matrix has only 2,026 unknowns, individual pipe calculations take a larger share of the run. In a profile of 238 iterations, coefficient evaluation took 49.19 ms, head recovery 17.14 ms and flow updates 17.44 ms. The sparse solve itself took 20.06 ms. This explains the focus of the next changes.

<a id="commit-9fe5ff6"></a>

### 13 · 9fe5ff6 · Establish a common timing method

Two library drivers measure three phases separately. The C driver opens and initializes EPANET 2.3.5, then steps through hydraulic events. Rust reads the file, initializes hydraulics and runs the requested series. Both collect heads, flows and demands in memory. Timing excludes startup, CLI output, serialization, water quality, verification and cleanup.

This commit adds pinned build scripts, randomized timing rounds, numerical comparisons and the first PDF. It excludes generated PDFs from the crate package and derives the regression test's report count from the input. It leaves the hydraulic algorithm unchanged.

| Study A · one day | Read (ms) | Init (ms) | Solve (ms) | Total (ms) |
| --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5, with results | 30.89 | 11.01 | 591.14 | 635.01 |
| Rust step 00, sequential | 23.57 | 17.76 | 850.59 | 893.56 |
| Rust step 12, sequential | 22.18 | 9.81 | 159.36 | 191.60 |

EPANET took 546.84 ms without collecting results. The study uses 591.14 ms for comparison because both libraries then return the same kinds of arrays. Each total is the median of the per-run sums.

> [epanet.c](epanet.c) · [rs.rs](rs.rs) · [measure.py](measure.py) · [Study A results](data/summary.csv) · [Profile](ordered/profile.csv)

<a id="commit-f373665"></a>

### 14 · f373665 · Look up a shared pattern once

Previously each demand category looked up its multiplier separately. `PatternPlan` now groups the first demand of each junction by its explicit or default pattern. If 1,000 junctions have the same first pattern, one lookup suffices. Each junction still multiplies its own base demand. Additional categories retain their addition order to avoid rounding changes. Reservoir heads remain separate.

> [src/solver/state.rs](../../src/solver/state.rs) · `PatternPlan::new`, `apply_to` · Study B, one thread · **155.66 → 149.56 ms**

<a id="commit-4765eaa"></a>

### 15 · 4765eaa · Store complete paths together

The ordered solver packs whole paths and their attached branches into blocks targeting 512 segments. A path stays intact even if it takes the block over that size. `FixedPipes` stores laminar terms and transition polynomial coefficients once. Terms depending on flow still change on every iteration. Pipes with minor losses retain scalar handling where needed.

At this point each block combined head recovery and flow updates in one walk per iteration. Step 20 separates the trees and postpones recovery. The eligibility checks on page 2 protect the general time loop.

> [ordered.rs](../../src/solver/reduction/ordered.rs) · `SolvePlan::ordered` · [pipe.rs](../../src/model/pipe.rs) · Study B, one thread · **149.56 → 128.52 ms**

---

# Workers inside one hydraulic iteration

The ordered solver can share work across CPU cores while preserving the previous report as the starting point. All workers must finish calculating path coefficients before the solver assembles the shared matrix. They must finish updating flows before the next iteration starts.

<a id="commit-2e7d921"></a>

### 16 · 2e7d921 · Split path work across CPU workers

`solve_hydraulics_ordered(n)` and `--ordered-threads n` use one Rayon pool for the series. Worker count is limited by the available CPUs and the number of blocks. The API uses the calling thread for zero or one worker. The CLI accepts positive counts and treats this option and `--parallel` as mutually exclusive.

Workers linearize separate paths. One thread then assembles and solves the retained system. Workers use the new endpoint heads to update flows. The solver combines convergence statistics in a fixed order. Tests cover the resulting state, long paths and fallback for tanks and controls.

<!-- diagram:workers -->

| Ordered workers | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Solve (ms) | 127.95 | 92.10 | 83.45 | 78.45 | 79.31 | 80.87 | 99.01 | 111.18 |

<!-- end diagram -->

With one worker, the median changed from **128.52 to 127.95 ms**. Four workers gave the lowest one-day median of **78.45 ms**. Five were close at 79.31 ms, with overlapping middle ranges. Ten took 111.18 ms. Synchronization and the serial matrix work limit scaling. At four workers the median including reading and initialization was 108.17 ms.

> [src/simulation.rs](../../src/simulation.rs) · [ordered.rs](../../src/solver/reduction/ordered.rs) · `ordered_step` · [Worker results](ordered/summary.csv)

<a id="commit-d8316cb"></a>

### 17 · d8316cb · Separate the three CLI timers

The command-line timer now starts after the banner. It prints the file load separately, then measures simulation construction and hydraulic initialization, then solving. Writing files stays outside the solve measurement. A lower displayed solve time after this change alone does not establish a faster calculation.

> [src/main.rs](../../src/main.rs) · `run_solver`

<a id="commit-c00e048"></a>

### 18 · c00e048 · Measure CPU scaling and GPU overhead

This commit adds the worker comparison, profiling data and a stand-alone Metal experiment. With 238 synchronized evaluations on synthetic single-precision data, the pipe calculation took 39.31 ms and a copy-only control took 39.11 ms. Submitting 32 independent evaluations at once reduced the total to 2.78 ms.

An ordered Newton iteration needs the preceding flow update, which prevents this batching. The experiment excludes the matrix solve and precision conversion. The local Metal compiler rejected double precision. No GPU code was added to the hydraulic solver. This revision is the reference for study C.

> [ordered/compare.py](ordered/compare.py) · [Metal experiment](ordered/metal/README.md) · [metal.m](ordered/metal/metal.m)

---

# Getting below 100 ms on one thread

Study C measures three successive changes to the ordered solver. All three use a single CPU thread and advance the same 97 reports. The first removes repeated decisions, the second removes repeated calculations, and the third simplifies the arithmetic left inside the path.

<a id="commit-181c9e6"></a>

### 19 · 181c9e6 · Group paths by length

The solver now sorts complete paths by length so its inner loops take predictable numbers of iterations. An index maps each path back to its original position for matrix assembly, preserving the order of addition. Prepared pipe data now includes flow thresholds with rounding checks at the transition boundaries.

Throttle valves with a constant gradient can store it once. A zero first demand without an effective pattern can be skipped when the global multiplier is finite. Results matched the study C reference exactly on this benchmark.

> [ordered.rs](../../src/solver/reduction/ordered.rs) · `Reduction::blocks` · [valve.rs](../../src/model/valve.rs) · `constant_gradient` · [state.rs](../../src/solver/state.rs)

<a id="commit-dd3b55b"></a>

### 20 · dd3b55b · Use continuity and recover heads once

Return to the example on page 7. The solver knows the cumulative withdrawals before the three segments are 0, 2 and 5 L/s. It records those values once per report. For any proposed inlet flow Q, the target segment flows are Q, Q − 2 and Q − 5. The code applies each link's orientation and keeps damping when the update is relaxed.

The first undamped iteration establishes branch flows from downstream demand. Branch flow magnitudes still count in every convergence test. Their changes count in the first iteration, then vanish. Only after convergence does the solver recover interior and branch heads from the final linearization. If iteration one succeeds, branch coefficients use the flows entering the report. A regression test covers this case.

> [ordered.rs](../../src/solver/reduction/ordered.rs) · `Block::set_demands`, `Block::update`, `Block::recover`, `Trees::recover`

<a id="commit-03282bb"></a>

### 21 · 03282bb · Sum head drops directly

A pipe's local approximation is **head drop = g × new flow − b**, where g is the slope of its loss curve and b equals g times the old flow minus the old head loss. Earlier code computed a reciprocal slope and a correction, then converted them back. Eligible Darcy-Weisbach pipes now produce g and b directly. Other links can still convert their general coefficients.

For the three aligned pipes on page 7, let R be the sum of their slopes. Add the three offsets, twice the second slope and five times the third slope to obtain S. These weights are the cumulative withdrawals. The inlet flow is **(head at A − head at D + S) / R**. The solver needs one reciprocal for the path. Reversing a pipe changes the sign of its offset. The convergence settings are unchanged.

> [pipe.rs](../../src/model/pipe.rs) · `FixedPipes::linearize` · [ordered.rs](../../src/solver/reduction/ordered.rs) · `Block::linearize`

| Study C · one thread | One day (ms) | Time saved | Five days (ms) |
| --- | ---: | ---: | ---: |
| 18 · Reference | 125.85 | — | 596.24 |
| 19 · Prepared groups | 112.41 | 10.7% | 512.89 |
| 20 · Continuity | 98.82 | 12.1% | 456.81 |
| 21 · Direct head drops | 89.98 | 8.9% | 416.38 |

---

# What the measurements establish

These three commits check the ordered solver on the original benchmark and 56 other inputs. The hydraulic implementation stays at step 21.

<a id="commit-3f73428"></a>

### 22 · 3f73428 · Check the single-thread series

The build and comparison scripts gain a `--serial` study. They pin steps 18–21, time the same one-day and five-day schedules and compare every report. Grouping must still match the old values exactly. Continuity and direct gradients change floating-point order, so the checks allow the stated numerical tolerance. The four-worker and one-thread results must agree exactly with each other.

In the pipe test, step 21 replaced bitwise checks on reciprocal coefficients with checks on the slope and the reconstructed loss at the operating point to 1 part in 10¹³. This is separate from the network validation thresholds.

| Study C · one day | Read (ms) | Init (ms) | Solve (ms) | Total (ms) |
| --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5 | 32.06 | 10.76 | 593.99 | 638.23 |
| Step 21 · one thread | 20.22 | 9.25 | 89.98 | 120.32 |
| Step 21 · four workers | 20.71 | 9.32 | 77.20 | 107.16 |

The median single-thread solve was **6.60× as fast as EPANET**. Fourteen of 15 runs finished below 100 ms. The slowest took 116.91 ms. Against EPANET the maximum one-day differences were 0.0000163 m of head and 0.00236 m³/h of flow. Junction demands matched.

> [ordered/build.sh](ordered/build.sh) · [ordered/compare.py](ordered/compare.py) · [Study C results](ordered/serial/summary.csv) · [Accuracy](ordered/serial/accuracy.csv)

<a id="commit-49a15bb"></a>

### 23 · 49a15bb · Revise the performance report

The report generator and PDF now present the single-thread results, ordered worker counts and Metal experiment alongside the original 12 steps. They keep separate references for each study. This is also the Rust revision used in the example-network study.

> [report.py](report.py) · [Eight-page performance report](../../output/pdf/EPANET-RS-performance.pdf)

<a id="commit-371c13b"></a>

### 24 · 371c13b · Test 56 other inputs

The drivers and new scripts handle each network's dimensions, warnings, raw report times and repeated microsecond-scale runs. The local workflow used upstream EPANET at `610d4eb`. The library comparison used release 2.3.5. All 56 inputs were timed. Fifty passed, with six known exceptions and no unexpected failures or timeouts.

Across the 50 passing files, the median solve ratio was **1.48× versus original Rust** and **0.82× versus EPANET**. Rust beat EPANET on 20 files. The 40 steady-state and 10 extended cases had median ratios of 0.69× and 1.25× respectively. None of the 56 qualified for reduction. The extended cases had at most 92 junctions and the large cases were steady state.

Four known exceptions involved flows or heads on `exnet-3`, `exnet-3H`, `wolf-3` and `2fcvs`. The two Net3 variants requested averaged reports that the validator could not index. Their raw snapshots also showed flow differences from EPANET.

> [examples/README.md](examples/README.md) · [Per-file results](examples/summary.csv) · [Workflow exceptions](examples/validation.csv)

---

# Why Agadir1 needs a different approach

Agadir1 has 36,921 junctions, 15 reservoirs and 45,333 links. Pressure-reducing valves and a check valve prevent the passive reduction on page 7. The solver must keep the full system. The following two commits reduce the work required for each iteration of that system.

<a id="commit-79f96f0"></a>

### 25 · 79f96f0 · Balance only pressure-controlled endpoints

Previously, the presence of a pressure-regulating valve triggered a separate balance calculation at every node. The solver initialized every balance from emitters and demand, then visited all links to add incoming flow and subtract outgoing flow. Only two valve types read the balance. A pressure-reducing valve (PRV) reads its downstream end. A pressure-sustaining valve (PSV) reads its upstream end.

`PressureBalance::prepare` records each distinct regulated node, including nodes of initially inactive valves. It makes a list of the incident links and their direction in the original network order. For each iteration, the balance starts at minus emitter flow minus demand. The code uses delivered flow for pressure-dependent demand and prescribed demand otherwise.

**For Agadir1, 15 PRVs need 34 incident contributions.** The extra balance pass now visits those entries. Matrix assembly still accounts for every physical link. A test compares the selected balances bit for bit with a full scan for both demand models. The reported heads, flows and demands were unchanged.

> [src/solver/plan.rs](../../src/solver/plan.rs) · `PressureBalance::prepare` · [hydraulicsolver.rs](../../src/solver/hydraulicsolver.rs) · `calculate_excess_flows`

<a id="commit-4ebb289"></a>

### 26 · 4ebb289 · Precompute updates to later matrix columns

The earlier custom routine builds a row by gathering contributions from preceding columns. The new routine takes a finished column and immediately subtracts its contributions from later entries. The ordering from faer stays in place. The changed order of arithmetic can affect rounding. The code records where to put the input values and where each off-diagonal update will land.

**Example.** If the two values below a pivot are u and v after scaling, the solver subtracts u² and v² from their later diagonals and u × v from the entry connecting them. Its position depends on the network structure. The solver finds that position once and reuses it with fresh u and v at each iteration. It advances the right-hand side at the same time.

A column with d values below the pivot needs d × (d − 1) / 2 off-diagonal destinations. The solver rejects the table if the total exceeds twice the number of factor entries. It also keeps the row traversal for fewer than 256 unknowns or a single report. These checks apply to the matrix actually being solved, including a reduced matrix. The general faer fallback remains.

Tests compare the new route with faer, including a failed pivot followed by a retry, paired reports and factor reuse. All 56 example networks returned the same hydraulic values as before steps 25 and 26.

> [src/solver/linear.rs](../../src/solver/linear.rs) · `SimplicialPlan::new`, `ColumnPlan::new`, `ColumnPlan::solve` · [reduction.rs](../../src/solver/reduction.rs)

| Study D · one thread | Solve (ms) | Saved vs previous | Effect on output |
| --- | ---: | ---: | --- |
| 24 · Starting revision | 706.40 | — | Reference |
| 25 · Regulated endpoints | 616.13 | 12.8% | Identical values |
| 26 · Column updates | 542.00 | 12.0% | Small rounding changes |

---

# Agadir1 results and numerical limits

<a id="commit-6263591"></a>

### 27 · 6263591 · Record timings and agreement

This commit adds the Agadir1 study with phase medians, raw timings, accuracy comparisons, the input fingerprint and reproduction instructions. The network remains outside the repository. The solver is identical to step 26.

| Study D · one day | Read (ms) | Init (ms) | Solve (ms) | Total (ms) |
| --- | ---: | ---: | ---: | ---: |
| EPANET 2.3.5 | 78.86 | 25.11 | 1,393.31 | 1,499.05 |
| Starting Rust, one thread | 53.09 | 19.24 | 706.40 | 778.12 |
| Final Rust, one thread | 53.46 | 18.14 | 542.00 | 613.83 |
| Starting Rust, independent | 55.09 | 19.20 | 72.08 | 146.04 |
| Final Rust, independent | 50.67 | 18.26 | 51.05 | 121.29 |

The ordered run solved all 97 reports and took **23.3% less solve time**. It was 2.57× as fast as EPANET. A separate one-day `benchmark.inp` check in this same study went from 94.62 to 88.45 ms. Those were fresh measurements of both revisions.

## Which differences matter?

| Maximum absolute difference on Agadir1 | Head (m) | Flow (L/s) | Demand (L/s) |
| --- | ---: | ---: | ---: |
| Final ordered vs starting Rust | 0.00000210 | 0.00000588 | 0 |
| Final ordered vs EPANET | 0.001511 | 0.001639 | 0 |
| Final independent vs EPANET | 0.002433 | 0.038154 | 0 |

For a pair of results a and b, let M be the larger absolute value. The strict comparison allows an absolute difference up to **0.01 + 0.001 × M**. The workflow allows **0.1 + 0.01 × M**. Both use the input's reporting units. Cross-library comparisons omit reservoir demand because its definition differs.

Every ordered Agadir1 result passed the strict check. Independent mode had 324 of 4,397,301 flows outside that limit both before and after the changes. All passed the workflow limit. The earlier one-day benchmark already had 57,209 independent flow mismatches at step 00 and 57,207 at step 12. Use ordered solves when matching the time sequence matters.

**Model warning.** The 24 multipliers in each Agadir1 demand pattern advance every 15 minutes, so the patterns repeat after six hours. Independent mode copies 72 reports. Both libraries predict negative pressure at more than 10,000 positive-demand junctions in every report, reaching about −60.79 m of pressure head. Agreement between solvers cannot establish whether the specified demands can be supplied.

> [Agadir1 study](agadir/README.md) · [Raw timings](agadir/runs.csv) · [Full accuracy checks](agadir/accuracy.csv) · [Original series](data/accuracy.csv)

## Comparing the studies

All timings are release-build medians on an Apple M2 Pro. A and B used nine one-day rounds, C used 15, and D used 11. The five-day studies used five rounds. Independent mode used ten workers. The example study used 11 randomized rounds per file. Small differences between separately measured studies can reflect run-to-run variation.

---

# Commit index

The file count includes tests, documentation and saved data. The Markdown edition lists every affected file with added and removed line counts. For the patch behind a row, use `git show <hash>`. To focus on the hydraulic implementation, use `git show 4ebb289 -- src/solver/linear.rs`.

| Step | Commit | Change | Files | Page |
| --- | --- | --- | ---: | ---: |
| PRE | [`e86a90d`](#commit-e86a90d) | Respect the viscosity option | 7 | 3 |
| 00 | [`45f6740`](#commit-45f6740) | Pass link inputs together | 8 | 3 |
| 01 | [`5e9dd3a`](#commit-5e9dd3a) | Reduce work per input record | 2 | 3 |
| 02 | [`ca2bb9f`](#commit-ca2bb9f) | Build the sparse layout directly | 1 | 3 |
| 03 | [`03d4034`](#commit-03d4034) | Record the sparse elimination steps | 3 | 4 |
| 04 | [`757cc31`](#commit-757cc31) | Prepare link data once per run | 8 | 4 |
| 05 | [`5977ff5`](#commit-5977ff5) | Reuse state and write each report once | 3 | 4 |
| 06 | [`0e361c6`](#commit-0e361c6) | Share the first numerical factor | 3 | 5 |
| 07 | [`bce129d`](#commit-bce129d) | Copy a complete repeating cycle | 1 | 5 |
| 08 | [`1f5cd4d`](#commit-1f5cd4d) | Evaluate similar pipes together | 3 | 6 |
| 09 | [`995f132`](#commit-995f132) | Shorten the simplest row updates | 1 | 6 |
| 10 | [`528b0d7`](#commit-528b0d7) | Solve independent reports in pairs | 9 | 6 |
| 11 | [`886632b`](#commit-886632b) | Remove dead ends from the equations | 10 | 7 |
| 12 | [`a3ef300`](#commit-a3ef300) | Combine junctions along a series path | 3 | 7 |
| 13 | [`9fe5ff6`](#commit-9fe5ff6) | Establish a common timing method | 17 | 8 |
| 14 | [`f373665`](#commit-f373665) | Look up a shared pattern once | 1 | 8 |
| 15 | [`4765eaa`](#commit-4765eaa) | Store complete paths together | 4 | 8 |
| 16 | [`2e7d921`](#commit-2e7d921) | Split path work across CPU workers | 4 | 9 |
| 17 | [`d8316cb`](#commit-d8316cb) | Separate the three CLI timers | 1 | 9 |
| 18 | [`c00e048`](#commit-c00e048) | Measure CPU scaling and GPU overhead | 15 | 9 |
| 19 | [`181c9e6`](#commit-181c9e6) | Group paths by length | 4 | 10 |
| 20 | [`dd3b55b`](#commit-dd3b55b) | Use continuity and recover heads once | 2 | 10 |
| 21 | [`03282bb`](#commit-03282bb) | Sum head drops directly | 2 | 10 |
| 22 | [`3f73428`](#commit-3f73428) | Check the single-thread series | 10 | 11 |
| 23 | [`49a15bb`](#commit-49a15bb) | Revise the performance report | 3 | 11 |
| 24 | [`371c13b`](#commit-371c13b) | Test 56 other inputs | 14 | 11 |
| 25 | [`79f96f0`](#commit-79f96f0) | Balance only pressure-controlled endpoints | 2 | 12 |
| 26 | [`4ebb289`](#commit-4ebb289) | Precompute updates to later matrix columns | 3 | 12 |
| 27 | [`6263591`](#commit-6263591) | Record timings and agreement | 5 | 13 |

Steps 07, 10 and 12 reproduce the source trees of `perf-opt` (db5ff6b), `perf-opt-simd` (b5aa443) and `perf-opt-reduction` (33d7868). These are equivalent snapshots, so their changes appear once in the guide.

<!-- file inventory -->

## Files changed in each commit

Expand a revision to see all files in its patch. Counts come from `git show --numstat` for that revision against its parent.

<details>
<summary>PRE · e86a90d · Respect the viscosity option</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/io/input.rs` | 14 | 0 |
| `src/model/network/modify.rs` | 1 | 0 |
| `src/model/options.rs` | 56 | 0 |
| `src/model/pipe.rs` | 11 | 1 |
| `tests/solver_test.rs` | 42 | 0 |
| `tests/viscosity-absolute.inp` | 28 | 0 |
| `tests/viscosity.inp` | 28 | 0 |

</details>

<details>
<summary>00 · 45f6740 · Pass link inputs together</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/io/input.rs` | 0 | 4 |
| `src/model/link.rs` | 53 | 108 |
| `src/model/network/modify.rs` | 0 | 1 |
| `src/model/pipe.rs` | 14 | 36 |
| `src/model/pump.rs` | 9 | 23 |
| `src/model/valve.rs` | 24 | 22 |
| `src/solver/assembly.rs` | 14 | 10 |
| `src/solver/hydraulicsolver.rs` | 10 | 10 |

</details>

<details>
<summary>01 · 5e9dd3a · Reduce work per input record</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/io/input.rs` | 57 | 19 |
| `src/model/network/mod.rs` | 13 | 11 |

</details>

<details>
<summary>02 · ca2bb9f · Build the sparse layout directly</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/matrix.rs` | 62 | 22 |

</details>

<details>
<summary>03 · 03d4034 · Record the sparse elimination steps</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/hydraulicsolver.rs` | 11 | 27 |
| `src/solver/linear.rs` | 377 | 0 |
| `src/solver/mod.rs` | 1 | 0 |

</details>

<details>
<summary>04 · 757cc31 · Prepare link data once per run</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/model/link.rs` | 38 | 2 |
| `src/model/pipe.rs` | 90 | 59 |
| `src/model/valve.rs` | 43 | 18 |
| `src/simulation.rs` | 96 | 104 |
| `src/solver/assembly.rs` | 114 | 54 |
| `src/solver/hydraulicsolver.rs` | 140 | 117 |
| `src/solver/mod.rs` | 1 | 0 |
| `src/solver/plan.rs` | 100 | 0 |

</details>

<details>
<summary>05 · 5977ff5 · Reuse state and write each report once</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/simulation.rs` | 98 | 50 |
| `src/solver/result.rs` | 26 | 6 |
| `src/solver/state.rs` | 68 | 54 |

</details>

<details>
<summary>06 · 0e361c6 · Share the first numerical factor</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/simulation.rs` | 8 | 3 |
| `src/solver/hydraulicsolver.rs` | 119 | 42 |
| `src/solver/linear.rs` | 41 | 0 |

</details>

<details>
<summary>07 · bce129d · Copy a complete repeating cycle</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/simulation.rs` | 44 | 4 |

</details>

<details>
<summary>08 · 1f5cd4d · Evaluate similar pipes together</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/model/pipe.rs` | 170 | 17 |
| `src/solver/assembly.rs` | 17 | 8 |
| `src/solver/plan.rs` | 18 | 3 |

</details>

<details>
<summary>09 · 995f132 · Shorten the simplest row updates</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/linear.rs` | 32 | 19 |

</details>

<details>
<summary>10 · 528b0d7 · Solve independent reports in pairs</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `README.md` | 5 | 1 |
| `src/simulation.rs` | 50 | 22 |
| `src/solver/assembly.rs` | 25 | 11 |
| `src/solver/hydraulicsolver.rs` | 45 | 31 |
| `src/solver/lanes.rs` | 84 | 0 |
| `src/solver/linear.rs` | 89 | 28 |
| `src/solver/mod.rs` | 2 | 0 |
| `src/solver/paired.rs` | 316 | 0 |
| `src/solver/state.rs` | 16 | 6 |

</details>

<details>
<summary>11 · 886632b · Remove dead ends from the equations</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/simulation.rs` | 1 | 1 |
| `src/solver/hydraulicsolver.rs` | 22 | 3 |
| `src/solver/lanes.rs` | 28 | 0 |
| `src/solver/linear.rs` | 14 | 12 |
| `src/solver/matrix.rs` | 1 | 1 |
| `src/solver/mod.rs` | 1 | 0 |
| `src/solver/paired.rs` | 73 | 34 |
| `src/solver/plan.rs` | 16 | 0 |
| `src/solver/reduction.rs` | 405 | 0 |
| `tests/network_reduction_test.rs` | 155 | 0 |

</details>

<details>
<summary>12 · a3ef300 · Combine junctions along a series path</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `README.md` | 3 | 1 |
| `benchmarks/reduction.md` | 52 | 0 |
| `src/solver/reduction.rs` | 100 | 21 |

</details>

<details>
<summary>13 · 9fe5ff6 · Establish a common timing method</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `Cargo.toml` | 1 | 0 |
| `README.md` | 2 | 0 |
| `benchmarks/performance/README.md` | 84 | 0 |
| `benchmarks/performance/build-all.sh` | 27 | 0 |
| `benchmarks/performance/build-c.sh` | 26 | 0 |
| `benchmarks/performance/build-rs.sh` | 12 | 0 |
| `benchmarks/performance/commits.txt` | 13 | 0 |
| `benchmarks/performance/data/accuracy.csv` | 313 | 0 |
| `benchmarks/performance/data/runs.csv` | 393 | 0 |
| `benchmarks/performance/data/summary.csv` | 57 | 0 |
| `benchmarks/performance/epanet.c` | 131 | 0 |
| `benchmarks/performance/measure.py` | 105 | 0 |
| `benchmarks/performance/report.py` | 347 | 0 |
| `benchmarks/performance/rs.rs` | 53 | 0 |
| `benchmarks/performance/summary.py` | 61 | 0 |
| `output/pdf/EPANET-RS-performance.pdf` | Binary | Binary |
| `tests/network_reduction_test.rs` | 3 | 1 |

</details>

<details>
<summary>14 · f373665 · Look up a shared pattern once</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/state.rs` | 145 | 8 |

</details>

<details>
<summary>15 · 4765eaa · Store complete paths together</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/model/pipe.rs` | 186 | 14 |
| `src/simulation.rs` | 14 | 0 |
| `src/solver/reduction.rs` | 65 | 38 |
| `src/solver/reduction/ordered.rs` | 338 | 0 |

</details>

<details>
<summary>16 · 2e7d921 · Split path work across CPU workers</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/main.rs` | 12 | 1 |
| `src/simulation.rs` | 21 | 1 |
| `src/solver/reduction/ordered.rs` | 115 | 72 |
| `tests/network_reduction_test.rs` | 98 | 0 |

</details>

<details>
<summary>17 · d8316cb · Separate the three CLI timers</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/main.rs` | 11 | 15 |

</details>

<details>
<summary>18 · c00e048 · Measure CPU scaling and GPU overhead</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `README.md` | 8 | 4 |
| `benchmarks/performance/README.md` | 2 | 0 |
| `benchmarks/performance/build-rs.sh` | 3 | 2 |
| `benchmarks/performance/ordered/README.md` | 70 | 0 |
| `benchmarks/performance/ordered/accuracy.csv` | 103 | 0 |
| `benchmarks/performance/ordered/build.sh` | 34 | 0 |
| `benchmarks/performance/ordered/compare.py` | 93 | 0 |
| `benchmarks/performance/ordered/metal/README.md` | 14 | 0 |
| `benchmarks/performance/ordered/metal/metal-results.txt` | 25 | 0 |
| `benchmarks/performance/ordered/metal/metal.m` | 126 | 0 |
| `benchmarks/performance/ordered/profile.csv` | 35 | 0 |
| `benchmarks/performance/ordered/runs.csv` | 153 | 0 |
| `benchmarks/performance/ordered/summary.csv` | 21 | 0 |
| `benchmarks/performance/ordered/workers.svg` | 43 | 0 |
| `benchmarks/performance/rs.rs` | 13 | 0 |

</details>

<details>
<summary>19 · 181c9e6 · Group paths by length</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/model/pipe.rs` | 33 | 12 |
| `src/model/valve.rs` | 13 | 0 |
| `src/solver/reduction/ordered.rs` | 72 | 29 |
| `src/solver/state.rs` | 17 | 4 |

</details>

<details>
<summary>20 · dd3b55b · Use continuity and recover heads once</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/reduction/ordered.rs` | 238 | 212 |
| `tests/network_reduction_test.rs` | 16 | 0 |

</details>

<details>
<summary>21 · 03282bb · Sum head drops directly</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/model/pipe.rs` | 46 | 33 |
| `src/solver/reduction/ordered.rs` | 19 | 23 |

</details>

<details>
<summary>22 · 3f73428 · Check the single-thread series</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `README.md` | 2 | 0 |
| `benchmarks/performance/ordered/README.md` | 2 | 0 |
| `benchmarks/performance/ordered/build.sh` | 19 | 8 |
| `benchmarks/performance/ordered/compare.py` | 18 | 8 |
| `benchmarks/performance/ordered/serial/README.md` | 71 | 0 |
| `benchmarks/performance/ordered/serial/accuracy.csv` | 61 | 0 |
| `benchmarks/performance/ordered/serial/runs.csv` | 121 | 0 |
| `benchmarks/performance/ordered/serial/steps.svg` | 25 | 0 |
| `benchmarks/performance/ordered/serial/summary.csv` | 13 | 0 |
| `benchmarks/reduction.md` | 3 | 1 |

</details>

<details>
<summary>23 · 49a15bb · Revise the performance report</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `benchmarks/performance/README.md` | 9 | 3 |
| `benchmarks/performance/report.py` | 335 | 101 |
| `output/pdf/EPANET-RS-performance.pdf` | Binary | Binary |

</details>

<details>
<summary>24 · 371c13b · Test 56 other inputs</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `benchmarks/performance/README.md` | 2 | 0 |
| `benchmarks/performance/epanet.c` | 53 | 14 |
| `benchmarks/performance/examples/README.md` | 70 | 0 |
| `benchmarks/performance/examples/accuracy.csv` | 505 | 0 |
| `benchmarks/performance/examples/build.sh` | 22 | 0 |
| `benchmarks/performance/examples/measure.py` | 105 | 0 |
| `benchmarks/performance/examples/report.py` | 224 | 0 |
| `benchmarks/performance/examples/runs.csv` | 2465 | 0 |
| `benchmarks/performance/examples/summarize.py` | 60 | 0 |
| `benchmarks/performance/examples/summary.csv` | 57 | 0 |
| `benchmarks/performance/examples/validate.py` | 83 | 0 |
| `benchmarks/performance/examples/validation.csv` | 57 | 0 |
| `benchmarks/performance/rs.rs` | 31 | 1 |
| `output/pdf/EPANET-RS-example-networks.pdf` | Binary | Binary |

</details>

<details>
<summary>25 · 79f96f0 · Balance only pressure-controlled endpoints</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/hydraulicsolver.rs` | 65 | 16 |
| `src/solver/plan.rs` | 47 | 1 |

</details>

<details>
<summary>26 · 4ebb289 · Precompute updates to later matrix columns</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `src/solver/hydraulicsolver.rs` | 4 | 2 |
| `src/solver/linear.rs` | 288 | 46 |
| `src/solver/reduction.rs` | 1 | 1 |

</details>

<details>
<summary>27 · 6263591 · Record timings and agreement</summary>

| File at this revision | Added | Removed |
| --- | ---: | ---: |
| `benchmarks/performance/README.md` | 2 | 0 |
| `benchmarks/performance/agadir/README.md` | 72 | 0 |
| `benchmarks/performance/agadir/accuracy.csv` | 28 | 0 |
| `benchmarks/performance/agadir/runs.csv` | 89 | 0 |
| `benchmarks/performance/agadir/summary.csv` | 9 | 0 |

</details>
