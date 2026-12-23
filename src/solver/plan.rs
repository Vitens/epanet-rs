//! Per-simulation data shared by all hydraulic time steps. Rebuild this plan
//! at the start of each simulation, since properties can change without a
//! change in topology (e.g. pipe geometry, emitters, viscosity or patterns).

use crate::model::link::{LinkType, PassiveLink};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::pipe::PipeLoss;
use crate::model::valve::ValveType;
use crate::solver::hydraulicsolver::HydraulicSolver;

/// A pipe or throttle valve between unknown heads has exactly five scatter
/// indices. Keep these next to its loss data to avoid loading the much larger
/// network objects on every Newton iteration. Larger indices use the general
/// link path along with fixed-head connections and control valves.
pub(super) struct InteriorLink {
    /// Absent if the coefficient is already evaluated in the pipe batch.
    pub loss: Option<PassiveLink>,
    pub u: u32,
    pub v: u32,
    pub diag_u: u32,
    pub diag_v: u32,
    pub off_diag: u32,
}

impl InteriorLink {
    fn new(
        solver: &HydraulicSolver,
        network: &Network,
        i: usize,
        loss: PassiveLink,
    ) -> Option<Self> {
        let link = &network.links[i];
        let index = &solver.csc_indices[i];
        Some(Self {
            loss: Some(loss),
            u: solver.node_to_unknown[link.start_node]?.try_into().ok()?,
            v: solver.node_to_unknown[link.end_node]?.try_into().ok()?,
            diag_u: index.diag_u?.try_into().ok()?,
            diag_v: index.diag_v?.try_into().ok()?,
            off_diag: index.off_diag?.try_into().ok()?,
        })
    }
}

pub(super) struct Endpoints {
    pub start: usize,
    pub end: usize,
    pub disabled: bool,
    /// Coefficients do not depend on nodal heads, demands or excess flows.
    pub passive: bool,
}

/// Only PRVs and PSVs read excess flow, at their regulated endpoint.
/// Include all such endpoints even when a valve starts inactive.
pub(super) struct PressureBalance {
    pub node: usize,
    pub incident: Vec<(usize, bool)>, // (link, incoming), in network order
}

impl PressureBalance {
    fn prepare(network: &Network, endpoints: &[Endpoints]) -> Vec<Self> {
        let mut balances = Vec::new();
        if !network.contains_pressure_control_valve {
            return balances;
        }
        let mut index = vec![None; network.nodes.len()];
        for link in &network.links {
            let LinkType::Valve(valve) = &link.link_type else {
                continue;
            };
            let node = match valve.valve_type {
                ValveType::PRV => link.end_node,
                ValveType::PSV => link.start_node,
                _ => continue,
            };
            if index[node].is_none() {
                index[node] = Some(balances.len());
                balances.push(Self {
                    node,
                    incident: Vec::new(),
                });
            }
        }
        for (i, e) in endpoints.iter().enumerate() {
            if let Some(j) = index[e.start] {
                balances[j].incident.push((i, false));
            }
            if let Some(j) = index[e.end] {
                balances[j].incident.push((i, true));
            }
        }
        balances
    }
}

pub(crate) struct SolvePlan {
    pub(super) reduction: Option<Box<super::reduction::Reduction>>,
    pub(super) interior: Vec<Option<InteriorLink>>,
    pub(super) batched_pipes: Vec<(usize, PipeLoss)>,
    pub(super) endpoints: Vec<Endpoints>,
    pub(super) pressure_balances: Vec<PressureBalance>,
    pub(super) unknowns: Vec<usize>,
    pub(super) emitters: Vec<usize>,
    pub(crate) tanks: Vec<usize>,
}

impl SolvePlan {
    pub(crate) fn for_simulation(
        solver: &HydraulicSolver,
        network: &Network,
        state: &super::state::SolverState,
    ) -> Self {
        let mut plan = Self::new(solver, network);
        let times = &network.options.time_options;
        // Only amortize a second symbolic analysis over extended runs.
        if times.duration >= times.report_timestep && plan.unknowns.len() >= 256 {
            plan.reduction = super::reduction::Reduction::new(network, &plan, state).map(Box::new);
        }
        plan
    }

    pub(crate) fn new(solver: &HydraulicSolver, network: &Network) -> Self {
        let viscosity = network.options.kinematic_viscosity();
        let mut interior = Vec::with_capacity(network.links.len());
        let mut pipes = Vec::new();
        let mut endpoints = Vec::with_capacity(network.links.len());
        for (i, link) in network.links.iter().enumerate() {
            let start = link.start_node;
            let end = link.end_node;
            let loss = PassiveLink::new(link, viscosity);
            endpoints.push(Endpoints {
                start,
                end,
                disabled: network.nodes[start].disabled || network.nodes[end].disabled,
                passive: loss.is_some(),
            });
            let mut prepared = loss.and_then(|loss| InteriorLink::new(solver, network, i, loss));
            // Very small networks rarely fill even one batch per regime.
            if network.links.len() >= 16
                && let Some(p) = &mut prepared
                && let Some(PassiveLink::Pipe(pipe)) = p.loss
                && pipe.supports_batch()
            {
                pipes.push((i, pipe));
                p.loss = None;
            }
            interior.push(prepared);
        }

        let mut unknowns = Vec::with_capacity(solver.sparsity_pattern.nrows());
        let mut emitters = Vec::new();
        let mut tanks = Vec::new();
        for (i, node) in network.nodes.iter().enumerate() {
            match &node.node_type {
                NodeType::Junction(junction) if !node.disabled => {
                    unknowns.push(i);
                    if junction.emitter_coefficient > 0.0 {
                        emitters.push(i);
                    }
                }
                NodeType::Tank(_) => tanks.push(i),
                _ => {}
            }
        }
        Self {
            reduction: None,
            interior,
            pressure_balances: PressureBalance::prepare(network, &endpoints),
            endpoints,
            batched_pipes: pipes,
            unknowns,
            emitters,
            tanks,
        }
    }
}
