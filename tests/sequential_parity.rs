use epanet_rs::simulation::Simulation;

#[test]
fn check_valve_reopens_with_demand_behind_a_closed_link() {
    // EPANET 2.3.5, in metres and m³/h. Demand on the isolated branch
    // affects the upstream flow through the closed link's conductance.
    let mut simulation = Simulation::from_file("tests/closed-branch.inp").unwrap();
    let result = simulation.solve_hydraulics(false).unwrap();
    let network = &simulation.network;
    assert_eq!(result.heads.len(), 3);
    for (step, expected) in [236.51, 0.0, 236.51].into_iter().enumerate() {
        let head = result.heads[step][network.node_map["Main"]];
        let expected_head = if step == 1 { 10.0 } else { 19.99 };
        assert!(
            (head - expected_head).abs() < 0.01,
            "step {step}, Main: {head}"
        );
        let flows = &result.flows[step];
        let check = flows[network.link_map["Check"]];
        assert!((check - expected).abs() < 0.01, "step {step}: {check}");
        assert_eq!(flows[network.link_map["Shut"]], 0.0);
    }
    assert_eq!(result.flows[1][network.link_map["Check"]], 0.0);
}
