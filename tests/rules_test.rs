use epanet_rs::model::link::LinkStatus;
use epanet_rs::model::network::Network;
use epanet_rs::simulation::Simulation;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};

fn temp_path() -> String {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir()
        .join(format!(
            "epanet-rules-{}-{}.inp",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ))
        .to_string_lossy()
        .into_owned()
}

fn parse(contents: &str) -> Result<Network, epanet_rs::error::InputError> {
    let path = temp_path();
    fs::write(&path, contents).unwrap();
    let result = Network::from_file(&path);
    fs::remove_file(path).unwrap();
    result
}

fn check_flows(rows: &[Vec<f64>], expected: &[[f64; 3]]) {
    assert_eq!(rows.len(), expected.len());
    for (row, reference) in rows.iter().zip(expected) {
        for (q, target) in row.iter().zip(reference) {
            assert!(
                (q - target).abs() < 0.001,
                "got {row:?}, expected {reference:?}"
            );
        }
    }
}

// EPANET 2.3.5 EN_runH / EN_nextH trace for priority.inp. Equality crosses
// midnight and the second event is off-grid. A higher-priority OPEN (even
// when already open) wins the tie with the following CLOSED action.
#[test]
fn reference_trace_and_report_steps() {
    let mut sim = Simulation::from_file("tests/rules/priority.inp").unwrap();
    assert_eq!(sim.network.rules.len(), 4);
    sim.initialize_hydraulics().unwrap();
    let mut rows = Vec::new();
    let mut times = Vec::new();
    loop {
        times.push(sim.run_hydraulics().unwrap());
        let state = sim.solved_state().unwrap();
        let scale = sim.network.options.flow_units.per_cfs();
        rows.push(state.flows.iter().map(|q| q * scale).collect());
        if sim.next_hydraulic_timestep() == 0 {
            break;
        }
    }
    assert_eq!(times, [0, 300, 600, 900, 1200, 1800]);
    let open = [4., 4., 4.];
    let one_closed = [0., 6., 6.];
    check_flows(&rows, &[open, [0., 0., 12.], open, one_closed, open, open]);
    for parallel in [false, true] {
        sim.initialize_hydraulics().unwrap();
        let results = sim.solve_hydraulics(parallel).unwrap();
        check_flows(&results.flows, &[open, one_closed, open]);
    }
}

#[test]
fn round_trip_preserves_rules_and_timing() {
    let network = Network::from_file("tests/rules/priority.inp").unwrap();
    for extension in ["inp", "json", "mpk"] {
        let path = temp_path().replace(".inp", &format!(".{extension}"));
        network.save_network(&path).unwrap();
        let saved = Network::from_file(&path).unwrap();
        fs::remove_file(path).unwrap();
        assert_eq!(
            serde_json::to_value(&network.rules).unwrap(),
            serde_json::to_value(&saved.rules).unwrap()
        );
        assert_eq!(saved.options.time_options.rule_timestep, 300);
        let mut sim = Simulation::new(saved);
        check_flows(
            &sim.solve_hydraulics(false).unwrap().flows,
            &[[4., 4., 4.], [0., 6., 6.], [4., 4., 4.]],
        );
    }
}

const SIMPLE: &str = "[JUNCTIONS]
J 10 12
[RESERVOIRS]
R 50
[PIPES]
A R J 1000 150 100 0 Open
B R J 1000 150 100 0 Open
[OPTIONS]
Units LPS
[TIMES]
Duration 1
Report Timestep 0:30
[RULES]
";

#[test]
fn comments_case_and_last_rule_at_eof() {
    let net = parse(&format!(
        "{SIMPLE}rule First ; test
if system time >= 0:00:01

; another comment
Then pipe A status = closed ; inline
rule Second
if link A status is not open
then link B status is closed"
    ))
    .unwrap();
    let mut sim = Simulation::new(net);
    sim.initialize_hydraulics().unwrap();
    sim.run_hydraulics().unwrap();
    // Default rule step is a tenth of the effective hydraulic step.
    assert_eq!(sim.next_hydraulic_timestep(), 180);
    // All rules see the same pre-action state.
    assert_eq!(
        sim.state.as_ref().unwrap().statuses,
        [LinkStatus::Closed, LinkStatus::Open]
    );
}

#[test]
fn invalid_rule_clauses_are_rejected() {
    for input in [
        "IF SYSTEM TIME IS 1",
        "RULE r\nTHEN PIPE A STATUS IS OPEN",
        "RULE r\nIF SYSTEM TIME IS 1",
        "RULE r\nIF PIPE missing STATUS IS OPEN\nTHEN PIPE A STATUS IS CLOSED",
        "RULE r\nIF NODE missing PRESSURE ABOVE 1\nTHEN PIPE A STATUS IS CLOSED",
        "RULE r\nIF NODE J FILLTIME ABOVE 1\nTHEN PIPE A STATUS IS CLOSED",
        "RULE r\nIF PIPE B STATUS ABOVE OPEN\nTHEN PIPE A STATUS IS OPEN",
        "RULE r\nIF PIPE B STATUS IS 0\nTHEN PIPE A STATUS IS OPEN",
        "RULE r\nIF SYSTEM TIME IS 1\nELSE PIPE A STATUS IS CLOSED",
        "RULE r\nIF SYSTEM TIME IS 1\nTHEN PIPE A SETTING IS -1",
        "RULE r\nIF SYSTEM TIME IS 1\nTHEN PIPE A STATUS IS CLOSED\nOR SYSTEM TIME IS 2",
        "RULE r\nIF SYSTEM TIME IS 1\nTHEN PIPE A STATUS IS CLOSED\nPRIORITY NaN",
    ] {
        assert!(
            parse(&format!("{SIMPLE}{input}")).is_err(),
            "accepted {input}"
        );
    }
}

#[test]
fn references_protect_network_edits() {
    let mut net = Network::from_file("tests/rules/priority.inp").unwrap();
    assert!(net.remove_node("J", false).is_err());
    assert!(net.remove_link("A", false).is_err());
    assert_eq!(net.links.len(), 3);
    net.remove_link("A", true).unwrap();
    assert_eq!(net.rules.len(), 3);
    assert_eq!(net.rule_map["override"], 0);
    net.remove_node("J", true).unwrap();
    assert!(net.rules.is_empty() && net.rule_map.is_empty());
}

// EPANET 2.3.5 switches the supply pipe between scheduled reports. The
// third switch falls exactly on the report boundary at 4500 seconds.
#[test]
fn tank_levels_and_fill_drain_times() {
    let mut sim = Simulation::from_file("tests/rules/tank.inp").unwrap();
    sim.initialize_hydraulics().unwrap();
    let mut changes = vec![];
    let mut last = LinkStatus::Open;
    loop {
        let t = sim.run_hydraulics().unwrap();
        let status = sim.solved_state().unwrap().statuses[0];
        if status != last {
            changes.push(t);
            last = status;
        }
        if sim.next_hydraulic_timestep() == 0 {
            break;
        }
    }
    assert_eq!(changes, [840, 3720, 4500, 7080]);
}

#[test]
fn setting_zero_stops_pump_and_nonzero_restarts_it() {
    let mut sim = Simulation::from_file("tests/rules/pump.inp").unwrap();
    sim.initialize_hydraulics().unwrap();
    let p = sim.network.link_map["P"];
    for (n, speed) in [1., 0.8, 0.8, 0., 0., 0., 0.8, 0.8, 0.8, 0.8]
        .into_iter()
        .enumerate()
    {
        assert_eq!(sim.run_hydraulics().unwrap(), n * 300);
        let state = sim.solved_state().unwrap();
        assert_eq!(state.settings[p], speed);
        assert_eq!(state.statuses[p].is_closed(), speed == 0.);
        sim.next_hydraulic_timestep();
    }
}

#[test]
fn pressure_valve_thresholds_and_actions_use_input_units() {
    let source = include_str!("rules/valve.inp");
    for (unit, factor) in [("METERS", 1.), ("KPA", 6.895 * 0.4333 / 0.3048)] {
        let inp = source
            .replace("Units LPS", &format!("Units LPS\nPressure {unit}"))
            .replace("PRV 30", &format!("PRV {}", 30. * factor))
            .replace("ABOVE 25", &format!("ABOVE {}", 25. * factor))
            .replace("IS 20", &format!("IS {}", 20. * factor));
        let mut sim = Simulation::new(parse(&inp).unwrap());
        let k = sim.network.node_map["K"];
        let result = sim.solve_hydraulics(false).unwrap();
        for (row, expected) in result.heads.iter().zip([35., 35., 25., 25., 25.]) {
            assert!((row[k] - expected).abs() < 0.001, "{unit}: {row:?}");
        }
    }
}

#[test]
fn or_binds_more_tightly_than_and_and_times_keep_seconds() {
    let input = format!(
        "{SIMPLE}rule groups
if system time >= 0
or system time = 0:00:11
and system time >= 0:00:12
then pipe A status is closed
[TIMES]
Rule Timestep 0:00:05
Duration 0:00:23"
    );
    let mut sim = Simulation::new(parse(&input).unwrap());
    sim.initialize_hydraulics().unwrap();
    sim.run_hydraulics().unwrap();
    assert_eq!(sim.next_hydraulic_timestep(), 15);
    sim.run_hydraulics().unwrap();
    assert_eq!(sim.next_hydraulic_timestep(), 8);
}

#[test]
fn positive_demand_categories_and_absolute_flow() {
    let input = format!(
        "{SIMPLE}RULE demand
IF SYSTEM DEMAND IS 12
AND NODE J DEMAND IS 10
AND PIPE A FLOW ABOVE 4
AND PIPE A SETTING IS 100
AND RESERVOIR R GRADE IS 50
THEN PIPE A SETTING IS 0
[DEMANDS]
J 12
J -2"
    )
    .replace("A R J", "A J R");
    let mut sim = Simulation::new(parse(&input).unwrap());
    sim.initialize_hydraulics().unwrap();
    sim.run_hydraulics().unwrap();
    assert!(sim.solved_state().unwrap().flows[0] < 0.);
    assert_eq!(sim.next_hydraulic_timestep(), 180);
    assert_eq!(sim.state.as_ref().unwrap().statuses[0], LinkStatus::Closed);
}

#[test]
fn rule_step_aligns_after_a_simple_control_and_clips_at_report() {
    let source = format!(
        "{SIMPLE}RULE reopen
IF SYSTEM TIME IS 0:08
THEN PIPE A STATUS IS OPEN
[CONTROLS]
LINK A CLOSED AT TIME 0:07
[TIMES]
RULE TIMESTEP 0:05
REPORT TIMESTEP 0:13"
    );
    let mut sim = Simulation::new(parse(&source).unwrap());
    sim.initialize_hydraulics().unwrap();
    for (time, closed, step) in [
        (0, false, 420),
        (420, true, 180),
        (600, false, 180),
        (780, false, 780),
    ] {
        assert_eq!(sim.run_hydraulics().unwrap(), time);
        assert_eq!(sim.solved_state().unwrap().statuses[0].is_closed(), closed);
        assert_eq!(sim.next_hydraulic_timestep(), step);
    }
}

#[cfg(feature = "ffi")]
#[test]
fn ffi_reports_count_and_respects_rule_step() {
    use epanet_rs::ffi::analysis_options::EN_settimeparam;
    use epanet_rs::ffi::enums::{CountType, TimeParameter};
    use epanet_rs::ffi::error_codes::ErrorCode;
    use epanet_rs::ffi::hydraulic_solver::{EN_nextH, EN_openH, EN_runH};
    use epanet_rs::ffi::project::{EN_createproject, EN_deleteproject, EN_open};
    use epanet_rs::ffi::report::EN_getcount;
    use std::ptr::{null, null_mut};
    let mut project = null_mut();
    let mut count = 0;
    let mut dt = 0;
    // SAFETY: the live project handle and output buffers remain valid for all calls.
    unsafe {
        assert_eq!(EN_createproject(&mut project), ErrorCode::Ok);
        assert_eq!(
            EN_open(
                project,
                c"tests/rules/priority.inp".as_ptr(),
                null(),
                null()
            ),
            ErrorCode::Ok
        );
        assert_eq!(
            EN_getcount(project, CountType::RuleCount as i32, &mut count),
            ErrorCode::Ok
        );
        assert_eq!(count, 4);
        assert_eq!(
            EN_settimeparam(project, TimeParameter::RuleStep as i32, 0),
            ErrorCode::InvalidOptionValue
        );
        assert_eq!(
            EN_settimeparam(project, TimeParameter::RuleStep as i32, 60),
            ErrorCode::Ok
        );
        assert_eq!(EN_openH(project), ErrorCode::Ok);
        // EPANET 2.3.5 with one-minute checks: B closes at 60 s,
        // A closes at 180 s and opens again at 240 s.
        for expected in [60, 120, 60, 360, 240, 60, 900, 0] {
            assert_eq!(EN_runH(project, 0), ErrorCode::Ok);
            assert_eq!(EN_nextH(project, &mut dt), ErrorCode::Ok);
            assert_eq!(dt, expected);
        }
        assert_eq!(EN_deleteproject(project), ErrorCode::Ok);
    }
}
