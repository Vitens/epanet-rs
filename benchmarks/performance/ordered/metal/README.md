# Metal dispatch latency

The standalone test uses synthetic inputs and launch sizes matching 238 Newton iterations over 26,683 links. Each work item evaluates a turbulent Darcy–Weisbach pipe using single-precision arithmetic. The benchmark includes command encoding, submission and waiting on the CPU. Input and output buffers use shared memory. Pipeline compilation, allocation and validation are outside the timed region. The inputs stay on the GPU and there is no conversion between double and single precision.

On an Apple M2 Pro the median over 15 rounds was 39.31 ms for 238 pipe dispatches when the CPU waited for each result. A copy-only control took 39.11 ms. Grouping up to 32 independent dispatches before waiting brought the time down to 2.78 ms. The two synchronized measurements were very close relative to their run-to-run variation.

The batched trial uses independent outputs. Each hydraulic Newton iteration needs the result of the preceding one, so this batching strategy cannot directly accelerate that dependency chain. The measured times exclude the sparse solve and all other hydraulic work. They are a latency estimate for offloading coefficients alone. The runtime compiler rejected a Metal kernel using double precision. A GPU port using single precision would require separate numerical validation.

Run on a Mac with Metal available. The program compiles its shader at runtime.

```sh
clang -O3 -fobjc-arc -framework Foundation -framework Metal metal.m -o metal-bench
./metal-bench
```
