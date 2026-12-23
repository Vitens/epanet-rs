use epanet_rs::model::demand::Demand;
use epanet_rs::model::network::{JunctionData, Network, PatternData, PipeData, ReservoirData};
use epanet_rs::model::options::HeadlossFormula;
use epanet_rs::model::units::FlowUnits;
use epanet_rs::simulation::Simulation;
use epanet_rs::solver::hydraulicsolver::HydraulicSolver;
use epanet_rs::solver::result::SolverResult;
use epanet_rs::solver::state::SolverState;

fn network_with_paths_and_branches() -> Network {
    let mut net = Network::new(FlowUnits::CFS, HeadlossFormula::DarcyWeisbach);
    net.options.time_options.duration = 5 * net.options.time_options.report_timestep;
    for (id, multipliers) in [
        ("usage", vec![1.0, 0.8, 1.4, 1.2, 0.5]),
        ("supply", vec![1.3, 0.7, 0.9, 1.1, 1.2]),
    ] {
        net.add_pattern(id, &PatternData { multipliers }).unwrap();
    }
    for id in ["0", "1"] {
        net.add_reservoir(
            id,
            &ReservoirData {
                elevation: 100.0,
                head_pattern: (id == "0").then(|| "supply".into()),
                ..Default::default()
            },
        )
        .unwrap();
    }
    for i in 2..=321 {
        net.add_junction(
            &i.to_string(),
            &JunctionData {
                demands: vec![Demand {
                    basedemand: 0.001 * (1 + i % 3) as f64,
                    pattern: Some("usage".into()),
                    pattern_index: None,
                    name: None,
                }],
                ..Default::default()
            },
        )
        .unwrap();
    }
    let mut pipe = |u: usize, v: usize| {
        let id = net.links.len();
        let (start, end) = if id % 2 == 0 { (u, v) } else { (v, u) };
        net.add_pipe(
            &id.to_string(),
            &PipeData {
                start_node: start.to_string().into(),
                end_node: end.to_string().into(),
                length: 60.0,
                diameter: 8.0,
                roughness: 0.1,
                ..Default::default()
            },
        )
        .unwrap();
    };
    // Two parallel paths between 33 and 98, then a loop returning to 98.
    for (start, first, last, end) in [(0, 2, 129, 1), (33, 130, 193, 98), (98, 194, 225, 98)] {
        pipe(start, first);
        for i in first..last {
            pipe(i, i + 1);
        }
        pipe(last, end);
    }
    // A tree rooted halfway along a path and a leaf fed directly by a reservoir.
    pipe(66, 226);
    for i in 227..=320 {
        pipe(226 + (i - 227) / 2, i);
    }
    pipe(0, 321);
    net
}

#[test]
fn reconstructed_reports_match_full_junction_solves() {
    // After time zero there are two SIMD pairs and one unpaired report.
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let net = network_with_paths_and_branches();
    for parallel in [false, true] {
        let mut sim = Simulation::new(net.clone());
        let results = pool.install(|| sim.solve_hydraulics(parallel)).unwrap();
        assert_eq!(results.heads.len(), 6);
        assert!(results.flows[0][0] * results.flows[1][0] < 0.0);
        compare_to_full(&net, &results, parallel, [1e-5, 1e-6, 0.0]);
    }
}

#[test]
#[ignore = "full benchmark comparison, run in release mode"]
fn benchmark_against_full_system() {
    let net = Network::from_file("benchmarks/benchmark.inp").unwrap();
    let times = &net.options.time_options;
    let reports = times.duration / times.report_timestep + 1;
    for parallel in [false, true] {
        let results = Simulation::new(net.clone())
            .solve_hydraulics(parallel)
            .unwrap();
        assert_eq!(results.heads.len(), reports);
        let max_error = compare_to_full(&net, &results, parallel, [1e-5, 1e-3, 0.0]);
        println!(
            "parallel={parallel}, maximum absolute differences for heads, flows and demands {max_error:?}"
        );
    }
}

// Single-step solves retain all junctions. Match the warm start in each mode
// and compare every value after conversion from the solver's internal units.
fn compare_to_full(
    net: &Network,
    results: &SolverResult,
    parallel: bool,
    limits: [f64; 3],
) -> [f64; 3] {
    let solver = HydraulicSolver::new(net).unwrap();
    let mut initial = SolverState::new_with_initial_values(net);
    initial.apply_patterns(net, 0);
    let initial = solver.solve(net, &initial).unwrap();
    let h = net.options.unit_system.per_feet();
    let q = net.options.flow_units.per_cfs();
    let mut state = initial.clone();
    let mut max_error = [0.0_f64; 3];
    for step in 0..results.heads.len() {
        if step > 0 {
            if parallel {
                state.clone_from(&initial);
            }
            state.apply_patterns(net, step * net.options.time_options.report_timestep);
            state = solver.solve(net, &state).unwrap();
        }
        for (field, (name, actual, reference, scale)) in [
            ("head", &results.heads[step], &state.heads, h),
            ("flow", &results.flows[step], &state.flows, q),
            ("demand", &results.demands[step], &state.demands, q),
        ]
        .into_iter()
        .enumerate()
        {
            assert_eq!(actual.len(), reference.len());
            for (i, (&value, &internal)) in actual.iter().zip(reference).enumerate() {
                let delta = (value - internal * scale).abs();
                assert!(
                    delta <= limits[field],
                    "{name}[{i}] at report {step} (parallel={parallel}), absolute difference {delta}"
                );
                max_error[field] = max_error[field].max(delta);
            }
        }
    }
    max_error
}

fn check_ordered(net: &Network) -> SolverResult {
    let mut reference = Simulation::new(net.clone());
    let expected = reference.solve_hydraulics(false).unwrap();
    let last = reference.state.as_ref().unwrap();
    for workers in [1, 4] {
        let mut sim = Simulation::new(net.clone());
        let actual = sim.solve_hydraulics_ordered(workers).unwrap();
        for (field, got, want) in [
            ("heads", &actual.heads, &expected.heads),
            ("flows", &actual.flows, &expected.flows),
            ("demands", &actual.demands, &expected.demands),
        ] {
            assert_eq!(got.len(), want.len());
            for (step, (a, b)) in got.iter().zip(want).enumerate() {
                assert!(a == b, "{field} at report {step} with {workers} workers");
            }
        }
        assert!(sim.solved);
        assert_eq!(sim.time, reference.time);
        assert_eq!(sim.time, net.options.time_options.duration);
        let state = sim.state.as_ref().unwrap();
        assert_eq!(state.heads, last.heads);
        assert_eq!(state.flows, last.flows);
        assert_eq!(state.demands, last.demands);
        assert_eq!(state.emitter_flows, last.emitter_flows);
        assert_eq!(state.demand_flows, last.demand_flows);
        assert_eq!(state.statuses, last.statuses);
        assert_eq!(state.settings, last.settings);
        assert_eq!(state.resistances, last.resistances);
        assert_eq!(state.topology_version, last.topology_version);
        assert_eq!(state.properties_version, last.properties_version);
    }
    expected
}

#[test]
fn ordered_workers_preserve_sequential_reports_and_state_across_paths() {
    // The existing fixture includes a loop, patterned reservoir and varying demands.
    // Add eight long paths sharing two retained junctions. Attach a short tree
    // halfway along each so its parent head must come from the right path.
    let mut net = network_with_paths_and_branches();
    for path in 0..8 {
        let first = net.nodes.len();
        let end = first + 520 + path;
        for i in first..end + 4 {
            net.add_junction(
                &i.to_string(),
                &JunctionData {
                    demands: vec![Demand {
                        basedemand: 0.00001 * (1 + i % 5) as f64,
                        pattern: Some("usage".into()),
                        pattern_index: None,
                        name: None,
                    }],
                    ..Default::default()
                },
            )
            .unwrap();
        }
        let mut pipe = |u: usize, v: usize| {
            let id = net.links.len();
            let (start, end) = if id % 3 == 0 { (v, u) } else { (u, v) };
            net.add_pipe(
                &id.to_string(),
                &PipeData {
                    start_node: start.to_string().into(),
                    end_node: end.to_string().into(),
                    length: 10.0,
                    diameter: 6.0 + (path % 3) as f64,
                    roughness: 0.1,
                    minor_loss: if id % 17 == 0 { 0.2 } else { 0.0 },
                    ..Default::default()
                },
            )
            .unwrap();
        };
        pipe(33, first);
        for i in first + 1..end {
            pipe(i - 1, i);
        }
        pipe(end - 1, 98);
        pipe(first + 260, end);
        pipe(end, end + 1);
        pipe(end, end + 2);
        pipe(end + 1, end + 3);
    }
    let results = check_ordered(&net);
    assert_ne!(results.demands[0], results.demands[1]);
    assert_ne!(results.heads[0][0], results.heads[1][0]);
    compare_to_full(&net, &results, false, [1e-5, 1e-6, 0.0]);
}

#[test]
fn ordered_workers_fall_back_to_sequential_tank_and_control_updates() {
    let net = Network::from_file("tests/2tanks-controls.inp").unwrap();
    check_ordered(&net);
}

#[test]
fn first_iteration_uses_previous_flows_for_branch_head_loss() {
    // Force acceptance of the first Newton update. The new flow in a
    // dead end already equals its demand, but this iteration's head loss
    // was linearized at the flow entering the step.
    let mut net = network_with_paths_and_branches();
    net.options.max_trials = 1;
    net.options.accuracy = 1e9;
    let reports = check_ordered(&net);
    compare_to_full(&net, &reports, false, [1e-5, 1e-6, 0.0]);
    for (flows, demands) in reports.flows.iter().zip(&reports.demands) {
        // The last pipe is the sole supply of junction 321.
        assert_eq!(flows.last().unwrap().abs(), demands[321]);
    }
}
