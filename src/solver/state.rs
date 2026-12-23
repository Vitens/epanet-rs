//! Per-step mutable solver state (flows, heads, demands, statuses, settings, resistances).

use hashbrown::HashMap;
use simplelog::debug;

use crate::model::control::ControlCondition;
use crate::model::link::{LinkStatus, LinkTrait};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::DemandModel;
use crate::model::units::{Cfs, Ft3};
use crate::utils::time::seconds_to_hhmmss;

/// The solver state is the initial/final state of the solver for a single step
#[derive(Debug, Clone)]
pub struct SolverState {
    pub flows: Vec<f64>,
    pub heads: Vec<f64>,
    pub demands: Vec<f64>,
    pub emitter_flows: Vec<f64>,
    pub demand_flows: Vec<f64>,
    pub statuses: Vec<LinkStatus>,
    pub settings: Vec<f64>,
    pub resistances: Vec<f64>,
    /// version of the topology of the network on which the state was created
    pub topology_version: u32,
    /// version of the properties of the network on which the state was created
    pub properties_version: u32,
}

impl SolverState {
    /// Create a new solver state with the initial values for the flows, heads, demands and statuses and calculate resistances
    pub fn new_with_initial_values(network: &Network) -> Self {
        // get the initial emitter flows
        let initial_emitter_flows = network
            .nodes
            .iter()
            .map(|n| {
                if n.disabled {
                    return 0.0;
                }
                if let NodeType::Junction(junction) = &n.node_type {
                    if junction.emitter_coefficient > 0.0 {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    0.0
                }
            })
            .collect::<Vec<f64>>();

        Self {
            flows: network
                .links
                .iter()
                .map(|l| l.initial_flow())
                .collect::<Vec<f64>>(),
            heads: network
                .nodes
                .iter()
                .map(|n| n.initial_head())
                .collect::<Vec<f64>>(),
            emitter_flows: initial_emitter_flows,
            demands: vec![0.0; network.nodes.len()],
            demand_flows: vec![0.0; network.nodes.len()],
            settings: network
                .links
                .iter()
                .map(|l| l.initial_setting())
                .collect::<Vec<f64>>(),
            statuses: network
                .links
                .iter()
                .map(|l| l.initial_status)
                .collect::<Vec<LinkStatus>>(),
            resistances: network
                .links
                .iter()
                .map(|l| l.resistance())
                .collect::<Vec<f64>>(),
            topology_version: network.topology_version,
            properties_version: network.properties_version,
        }
    }

    /// Applies demand and head patterns to the state at the given time.
    pub fn apply_patterns(&mut self, network: &Network, time: usize) {
        PatternPlan::new(network).apply(self, network, time);
    }

    /// Restore the starting state before applying the next set of patterns.
    /// Patterns overwrite demands and PDA flows. Resistances and versions
    /// stay fixed for the duration of a simulation.
    pub(crate) fn reset_for_patterns(&mut self, initial: &Self) {
        self.flows.copy_from_slice(&initial.flows);
        self.heads.copy_from_slice(&initial.heads);
        self.emitter_flows.copy_from_slice(&initial.emitter_flows);
        self.statuses.copy_from_slice(&initial.statuses);
        self.settings.copy_from_slice(&initial.settings);
    }

    /// Applies controls to the state at the given time.
    pub fn apply_controls(&mut self, network: &Network, time: usize) {
        let clocktime = (time + network.options.time_options.start_clocktime) % (24 * 3600);

        for control in &network.controls {
            // skip controls that are not pressure or level controls
            if matches!(
                control.condition,
                ControlCondition::LowPressure { .. } | ControlCondition::HighPressure { .. }
            ) {
                continue;
            }
            if matches!(
                control.condition,
                ControlCondition::LowLevel { .. } | ControlCondition::HighLevel { .. }
            ) && time == 0
            {
                continue;
            }
            if control.is_active(self, network, time, clocktime) {
                debug!(
                    "<yellow>Activating control: {:?} at time {}</>",
                    control,
                    seconds_to_hhmmss(clocktime)
                );
                control.activate(self, network);
            }
        }
    }

    /// Updates the tank levels for the given time step.
    pub fn update_tanks(&mut self, network: &Network, timestep: usize) {
        for (tank_index, node) in network.nodes.iter().enumerate() {
            if let NodeType::Tank(tank) = &node.node_type {
                // calculate the delta volume and new head for the tank
                let delta_volume = self.demands[tank_index] * timestep as Ft3;
                let new_head = tank.new_head(delta_volume, self.heads[tank_index]);
                self.heads[tank_index] = new_head;
            }
        }
    }

    /// Updates the state with the changes to the network.
    pub fn update_with_network_changes(&mut self, network: &mut Network) {
        // if the topology has changed, reset the state to the initial values
        if network.topology_version != self.topology_version {
            *self = SolverState::new_with_initial_values(network);
            // clear the updated nodes and links
            network.updated_nodes.clear();
            network.updated_links.clear();
        } else {
            for node_index in network.updated_nodes.iter() {
                let node = &network.nodes[*node_index];

                match &node.node_type {
                    NodeType::Junction(junction) => {
                        // set the emitter flow to 1.0 if the emitter coefficient is greater than 0.0 (and the node is not disabled), otherwise set it to 0.0
                        self.emitter_flows[*node_index] =
                            if junction.emitter_coefficient > 0.0 && !node.disabled {
                                1.0
                            } else {
                                0.0
                            };
                    }
                    NodeType::Tank(_) | NodeType::Reservoir(_) => {
                        // update the head
                        self.heads[*node_index] = node.initial_head();
                    }
                }
            }

            for link_index in network.updated_links.iter() {
                let link = &network.links[*link_index];
                // update the resistance of the link
                self.resistances[*link_index] = link.resistance();
                // reset the flow of the link to the initial flow
                self.flows[*link_index] = link.initial_flow();
                // reset the status of the link to the initial status
                // TODO: investigate whether this leads to inconsistent results when changing non-status parameters of the link
                self.statuses[*link_index] = link.initial_status;
            }
        }

        // clear the updated nodes and links
        network.updated_nodes.clear();
        network.updated_links.clear();

        self.properties_version = network.properties_version;
    }
}

/// Group the first demand of each junction by its effective pattern. These
/// entries write to distinct nodes, so each multiplier needs only one lookup
/// per step. Apply later categories in their original order at each junction.
pub(crate) struct PatternPlan {
    first_demands: HashMap<Option<usize>, Vec<(usize, Cfs)>>,
    additional_demands: Vec<(usize, Cfs, Option<usize>)>,
    reservoirs: Vec<(usize, f64, usize)>,
}

impl PatternPlan {
    pub(crate) fn new(network: &Network) -> Self {
        let default = network
            .pattern_map
            .get(network.options.pattern.as_deref().unwrap_or("1"))
            .copied();
        let mut first_demands = HashMap::<_, Vec<_>>::new();
        let mut additional_demands = Vec::new();
        let mut reservoirs = Vec::new();
        for (i, node) in network.nodes.iter().enumerate() {
            match &node.node_type {
                NodeType::Reservoir(reservoir) => {
                    if let Some(index) = reservoir.head_pattern_index {
                        reservoirs.push((i, node.elevation, index));
                    }
                }
                NodeType::Junction(junction) if !node.disabled => {
                    if let Some((first, rest)) = junction.demands.split_first() {
                        // A zero base with no pattern cannot contribute after
                        // demands.fill(0.0). Keep nonfinite products observable.
                        let pattern = first.pattern_index.or(default);
                        if first.basedemand != 0.0
                            || pattern.is_some()
                            || !network.options.demand_multiplier.is_finite()
                        {
                            first_demands
                                .entry(pattern)
                                .or_default()
                                .push((i, first.basedemand));
                        }
                        for demand in rest {
                            additional_demands.push((
                                i,
                                demand.basedemand,
                                demand.pattern_index.or(default),
                            ));
                        }
                    }
                }
                _ => {}
            }
        }
        Self {
            first_demands,
            additional_demands,
            reservoirs,
        }
    }

    pub(crate) fn apply(&self, state: &mut SolverState, network: &Network, time: usize) {
        self.apply_to(&mut state.heads, &mut state.demands, network, time);
        if network.options.demand_model == DemandModel::PDA {
            state.demand_flows.copy_from_slice(&state.demands);
        }
    }

    pub(super) fn apply_to(
        &self,
        heads: &mut [f64],
        demands: &mut [f64],
        network: &Network,
        time: usize,
    ) {
        let options = &network.options;
        let times = &options.time_options;
        let period = (times.pattern_start + time) / times.pattern_timestep;
        let multiplier = |index: usize| {
            let values = &network.patterns[index].multipliers;
            values[period % values.len()]
        };
        for &(i, elevation, index) in &self.reservoirs {
            heads[i] = elevation * multiplier(index);
        }
        demands.fill(0.0);
        for (&pattern, nodes) in &self.first_demands {
            let factor = pattern.map_or(1.0, multiplier);
            for &(i, base) in nodes {
                demands[i] += base * factor * options.demand_multiplier;
            }
        }
        for &(i, base, pattern) in &self.additional_demands {
            demands[i] += base * pattern.map_or(1.0, multiplier) * options.demand_multiplier;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::demand::Demand;
    use crate::model::network::{JunctionData, PatternData, ReservoirData};
    use crate::model::options::HeadlossFormula;
    use crate::model::units::FlowUnits;

    fn demand(base: f64, pattern: Option<&str>) -> Demand {
        Demand {
            basedemand: base,
            pattern: pattern.map(Into::into),
            pattern_index: None,
            name: None,
        }
    }

    #[test]
    fn grouped_patterns_preserve_defaults_periods_and_category_order() {
        let mut net = Network::new(FlowUnits::CFS, HeadlossFormula::DarcyWeisbach);
        for (id, multipliers) in [("1", vec![1., 2.]), ("other", vec![1., 3., 4.])] {
            net.add_pattern(id, &PatternData { multipliers }).unwrap();
        }
        for (id, demands) in [
            ("default", vec![demand(3., None)]),
            ("explicit", vec![demand(2., Some("1"))]),
            (
                "ordered",
                vec![
                    demand(1e20, None),
                    demand(-1e20, Some("other")),
                    demand(1., None),
                ],
            ),
            ("empty", vec![]),
            ("disabled", vec![demand(4., None)]),
        ] {
            net.add_junction(
                id,
                &JunctionData {
                    demands,
                    ..Default::default()
                },
            )
            .unwrap();
        }
        net.nodes[4].disabled = true;
        net.add_reservoir(
            "R",
            &ReservoirData {
                elevation: 10.,
                head_pattern: Some("other".into()),
                ..Default::default()
            },
        )
        .unwrap();
        net.options.time_options.pattern_start = 100;
        net.options.time_options.pattern_timestep = 100;
        net.options.demand_multiplier = 0.5;
        net.options.demand_model = DemandModel::PDA;
        let mut state = SolverState::new_with_initial_values(&net);
        state.demands.fill(9.);
        let plan = PatternPlan::new(&net);
        plan.apply(&mut state, &net, 0);
        assert_eq!(state.heads[5], 30.);
        assert_eq!(&state.demands[..2], &[3., 2.]);
        assert_eq!(&state.demands[3..], &[0.; 3]);
        assert_eq!(state.demand_flows, state.demands);
        plan.apply(&mut state, &net, 500);
        // Both patterns have wrapped. Moving the small category ahead of
        // the cancellation of the first two would round it away.
        assert_eq!(state.demands[2], 0.5);
        assert_eq!(state.heads[5], 10.);

        net.options.pattern = Some("other".into());
        PatternPlan::new(&net).apply(&mut state, &net, 0);
        assert_eq!(&state.demands[..2], &[4.5, 2.]);
    }

    #[test]
    fn zero_base_still_observes_nonfinite_multiplier_and_missing_default_is_unity() {
        let mut net = Network::new(FlowUnits::CFS, HeadlossFormula::DarcyWeisbach);
        net.add_pattern(
            "unused",
            &PatternData {
                multipliers: vec![],
            },
        )
        .unwrap();
        net.add_pattern(
            "bad",
            &PatternData {
                multipliers: vec![f64::INFINITY],
            },
        )
        .unwrap();
        for (id, entry) in [
            ("zero", demand(0., Some("bad"))),
            ("constant", demand(2., None)),
            ("unpatterned-zero", demand(0., None)),
        ] {
            net.add_junction(
                id,
                &JunctionData {
                    demands: vec![entry],
                    ..Default::default()
                },
            )
            .unwrap();
        }
        let mut state = SolverState::new_with_initial_values(&net);
        PatternPlan::new(&net).apply(&mut state, &net, 0);
        assert!(state.demands[0].is_nan());
        assert_eq!(state.demands[1], 2.);
        assert_eq!(state.demands[2], 0.);
        net.options.demand_multiplier = f64::INFINITY;
        PatternPlan::new(&net).apply(&mut state, &net, 0);
        assert!(state.demands[2].is_nan());
    }
}
