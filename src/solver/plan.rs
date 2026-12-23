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
/// indices. Store these separately from loss data to avoid loading the much larger
/// network objects on every Newton iteration. Larger indices use the general
/// link path along with fixed-head connections and control valves.
pub(super) struct InteriorLink {
    pub u: u32,
    pub v: u32,
    pub diag_u: u32,
    pub diag_v: u32,
    pub off_diag: u32,
}

impl InteriorLink {
    fn new(solver: &HydraulicSolver, network: &Network, i: usize) -> Option<Self> {
        let link = &network.links[i];
        let index = &solver.csc_indices[i];
        Some(Self {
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
    pub pressure_valve: bool,
}

pub(crate) struct SolvePlan {
    pub(super) interior: Vec<Option<InteriorLink>>,
    pub(super) batched_pipes: Vec<(usize, PipeLoss)>,
    pub(super) other_losses: Vec<(usize, PassiveLink)>,
    pub(super) endpoints: Vec<Endpoints>,
    pub(super) unknowns: Vec<usize>,
    pub(super) emitters: Vec<usize>,
    pub(super) status_checks: Vec<usize>,
    pub(crate) tanks: Vec<usize>,
}

impl SolvePlan {
    pub(crate) fn new(solver: &HydraulicSolver, network: &Network) -> Self {
        let viscosity = network.options.kinematic_viscosity();
        let mut interior = Vec::with_capacity(network.links.len());
        let mut pipes = Vec::new();
        let mut other_losses = Vec::new();
        let mut status_checks = Vec::new();
        let mut endpoints = Vec::with_capacity(network.links.len());
        for (i, link) in network.links.iter().enumerate() {
            let start = link.start_node;
            let end = link.end_node;
            let loss = PassiveLink::new(link, viscosity);
            let disabled = network.nodes[start].disabled || network.nodes[end].disabled;
            let periodic = matches!(&link.link_type, LinkType::Pipe(p) if p.check_valve)
                || matches!(link.link_type, LinkType::Pump(_))
                || matches!(network.nodes[start].node_type, NodeType::Tank(_))
                || matches!(network.nodes[end].node_type, NodeType::Tank(_));
            if periodic && !disabled {
                status_checks.push(i);
            }
            endpoints.push(Endpoints {
                start,
                end,
                disabled,
                pressure_valve: matches!(&link.link_type, LinkType::Valve(v) if matches!(v.valve_type, ValveType::PRV | ValveType::PSV)),
            });
            let prepared = loss.and_then(|_| InteriorLink::new(solver, network, i));
            if let Some(loss) = loss
                && prepared.is_some()
            {
                if let PassiveLink::Pipe(pipe) = loss
                    && pipe.supports_batch()
                    && network.links.len() >= 16
                {
                    pipes.push((i, pipe));
                } else {
                    other_losses.push((i, loss));
                }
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
            interior,
            endpoints,
            batched_pipes: pipes,
            other_losses,
            unknowns,
            emitters,
            status_checks,
            tanks,
        }
    }
}
