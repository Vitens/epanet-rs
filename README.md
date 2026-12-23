# EPANET-RS

A fast, modern and safe re-implementation of the EPANET2 hydraulic solver, written in Rust.

[![Rust](https://github.com/vitens/epanet-rs/actions/workflows/rust.yml/badge.svg)](https://github.com/vitens/epanet-rs/actions/workflows/rust.yml)
[![crate](https://img.shields.io/crates/v/epanet-rs.svg)](https://crates.io/crates/epanet-rs)
![docs.rs](https://img.shields.io/docsrs/epanet-rs)


Dual-licensed under [Apache 2.0](LICENSE-APACHE) or [MIT](LICENSE-MIT).

## Background

The EPANET2 solver has been the industry standard for hydraulic network simulation for decades due to its robustness, numerical stability, and extensive validation. Its algorithms and results are widely trusted in both academic and industrial applications.
The core EPANET2 codebase, however, is several decades old and written in C, making it difficult to maintain, extend, and optimize using modern software engineering practices. In addition, the original implementation predates modern CPU architectures and therefore does not fully exploit multi-core processors or SIMD (Single Instruction, Multiple Data) capabilities.

Modern applications of the EPANET solver, such as monte-carlo simulations, leak detection algorithms and real-time digital twins of huge networks require a more modern implementation, with better performance and maintainability.

`epanet-rs` is a modern reimplementation of the EPANET2 hydraulic solver written in Rust, designed to preserve the original algorithms and numerical behavior while enabling safer memory management, improved maintainability, and performance optimizations through multi-threading and SIMD acceleration.  

`epanet-rs` runs about as fast as the original EPANET2_3 solver in sequential mode, and up to 5 times faster in parallel mode for extended period simulations for supported networks (no tanks/controls)!

## Design Goals

- **Numerical Parity** with EPANET2_3 solver (hyd_2_3 branch), ensuring identical or equivalent results for the same input
- **High Performance** through multi-threading, SIMD acceleration and a modern, [faer](https://crates.io/crates/faer) based sparse solver
- **Parallelization** of the solver loop by rewriting the solver to return vectors of heads and flows instead of in-place assignment
- **Memory Safety** through Rust's ownership and borrowing system
- **Modern API** with a focus on ease of use and parallelization
- **Backwards Compatibility** with EPANET2_3 network API methods

## Usage

### Command Line Interface

```bash
# Run simulation
epanet-rs run <network_file.inp>

# Run with output file (.json format)
epanet-rs run <network_file.inp> output.json

# Share each hydraulic step across up to four CPU workers, in time order
epanet-rs run <network_file.inp> --ordered-threads 4

# Run with parallel solving (for extended period simulations without tanks/controls)
epanet-rs run <network_file.inp> --parallel

# Convert network to different format (JSON or MessagePack)
epanet-rs convert <network_file.inp> output.json
epanet-rs convert <network_file.inp> output.msgpack

# Validate results against EPANET
epanet-rs validate <network_file.inp>
```

Release builds automatically group Darcy–Weisbach pipes by flow regime so the compiler can evaluate their coefficients with SIMD.

On eligible demand-driven networks, extended-period simulations automatically [reduce the hydraulic matrix](benchmarks/reduction.md) by removing dead ends and combining paths through degree-two junctions. The solver reconstructs all node heads and updates every original link. Changing the order of the calculations can introduce small floating-point differences.

The [single-thread benchmarks](benchmarks/performance/ordered/serial/README.md) measure the default solver. It uses downstream demand to calculate dead-end flows and reconstructs interior heads once each timestep has converged.

With `--ordered-threads N` or `simulation.solve_hydraulics_ordered(N)`, workers share the pipe calculations within each iteration. Each timestep starts from the previous solution. This option applies to eligible reduced networks and falls back to sequential execution on other networks. The default `solve_hydraulics(false)` uses one worker. See the [ordered performance and accuracy measurements](benchmarks/performance/ordered/README.md).

With `--parallel` or `simulation.solve_hydraulics(true)`, independent reports start from the time-zero solution. Eligible networks with pipes and throttle valves can solve two reports together. Each report retains its own damping and convergence checks. The different starting point can change the converged flows.

The [performance report](output/pdf/EPANET-RS-performance.pdf) compares input reading, initialization and hydraulic solving with EPANET 2.3.5. The [benchmark notes](benchmarks/performance/README.md) link the measurements to individual commits and explain how to reproduce them.

### Rust API 

```rust
use epanet_rs::simulation::Simulation;

let mut simulation = Simulation::from_file("test.inp").unwrap();
let results = match simulation.solve_hydraulics(false) {
  Ok(results) => results,
  Err(e) => {
    eprintln!("Solver failed: {}", e);
    std::process::exit(1);
  }
};
```
## Building

```bash
# Debug build
cargo build

# Release build (optimized)
cargo build --release
```

## Testing

```bash
# Run all tests
cargo test

# Run solver tests
cargo test --test solver_test
```

## Supported Features and To-Do

- [x] INP file support
- [x] Parallel Hydraulic Solver for extended period simulations
- [x] (Partial) Backwards compatibility with EPANET2_3 network API methods
- [x] Pressure dependent demand simulation
- [x] CONTROLS
- [x] EMITTERS
- [ ] LEAKAGE
- [ ] RULES
- [ ] ENERGY
- [ ] Quality simulation

## Dependencies

- [faer](https://crates.io/crates/faer) - Sparse linear algebra
- [rayon](https://crates.io/crates/rayon) - Parallel iteration
- [hashbrown](https://crates.io/crates/hashbrown) - Fast hash maps
- [serde](https://crates.io/crates/serde) - Serialization
- [clap](https://crates.io/crates/clap) - Command line parsing
- [fastapprox](https://crates.io/crates/fastapprox) - Fast approximations
- [log](https://crates.io/crates/log) - Logging
- [simplelog](https://crates.io/crates/simplelog) - Logging
- [time](https://crates.io/crates/time) - Time
- [strum](https://crates.io/crates/strum) - String enums
- [thiserror](https://crates.io/crates/thiserror) - Error handling

## Collaboration guidelines

This library is under active development. Until it is feature-complete, we want to keep close control over its API, architecture, and implementation. **We are therefore not accepting pull requests at this stage.**

We are building an **improved and extended version of EPANET**, rather than a one-to-one rewrite of the original C codebase. Existing behavior and implementation choices inform our work, but we may deliberately revisit them to improve the design, functionality, and maintainability of the library.

Ideas, suggestions, and bug reports are welcome. If you would like something changed, **please open an issue first** so we can discuss the problem, proposed behavior, and how it fits into the library. This includes changes to the public API, architecture, dependencies, and existing code.

**We do not accept AI-generated code contributions.** Generating more code is not our bottleneck; deciding what belongs in the library and taking responsibility for its design and maintenance is. If we choose to use AI during development, we will do so ourselves under our own review.

The most useful contribution right now is a clear issue: explain your use case, describe the limitation or bug, and include a small reproducible example where relevant.

We may revisit this policy as the library matures.

## License

EPANET-RS is licensed under either of:

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE) or [http://www.apache.org/licenses/LICENSE-2.0](http://www.apache.org/licenses/LICENSE-2.0))
- MIT license ([LICENSE-MIT](LICENSE-MIT) or [http://opensource.org/licenses/MIT](http://opensource.org/licenses/MIT))

at your option.

## Acknowledgments

EPANET-RS is heavily inspired by [EPANET 2.3](https://github.com/OpenWaterAnalytics/EPANET) and implements the same hydraulic algorithms and models, with slight modifications to improve performance and memory safety. We acknowledge the original EPANET developers, the [OpenWaterAnalytics](https://github.com/OpenWaterAnalytics) team and the broader water distribution modeling community for their decades of work establishing these foundations.

## Author

Abel Heinsbroek (Vitens N.V.)
