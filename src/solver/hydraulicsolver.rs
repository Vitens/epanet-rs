//! Hydraulic solver based on the Global Gradient Algorithm (Todini & Pilati, 1987).

use crate::solver::linear::LinearScratch;
pub use crate::solver::linear::LinearSolver;
use crate::solver::plan::SolvePlan;
use faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot;
use faer::sparse::linalg::LltError;
use faer::sparse::{SparseColMat, SymbolicSparseColMat};

use crate::solver::matrix::*;
use crate::solver::state::SolverState;

use crate::model::units::Cfs;

use simplelog::{debug, error, warn};

use crate::constants::{BIG_VALUE, H_TOL, PDA_MIN_DIFF, Q_TOL};
use crate::error::SolverError;
use crate::model::control::ControlCondition;
use crate::model::link::{LinkStatus, LinkTrait, LinkType, StatusInputs};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::{DemandModel, SimulationOptions};
use crate::model::valve::ValveType;

/// Flow balance structure containing the total demand, total supply and error
pub struct FlowBalance {
    pub total_demand: Cfs,
    pub total_supply: Cfs,
    pub error: Cfs,
}

/// Iteration statistics structure containing the sum of the flow changes, the sum of the flows, the maximum flow change and the index of the link with the maximum flow change
#[derive(Default)]
pub struct IterationStatistics {
    pub sum_dq: Cfs,
    pub sum_q: Cfs,
    pub max_dq: Cfs,
    pub max_dq_index: usize,
    pub status_changed: bool,
}

impl IterationStatistics {
    pub fn relative_change(&self, options: &SimulationOptions) -> f64 {
        if self.sum_q > options.accuracy {
            self.sum_dq / self.sum_q
        } else {
            self.sum_dq
        }
    }
    pub fn max_dq_converted(&self, options: &SimulationOptions) -> Cfs {
        self.max_dq * options.flow_units.per_cfs()
    }
}

/// The main hydraulic solver struct
pub struct HydraulicSolver {
    /// global unknown-numbering map: node_to_unknown[node_index] = unknown_index
    pub node_to_unknown: Vec<Option<usize>>,
    /// symbolic sparsity pattern
    pub sparsity_pattern: SymbolicSparseColMat<usize>,
    /// symbolic Cholesky factorization
    pub symbolic_llt: LinearSolver,
    /// Fill-reducing permutation: perm_fwd[permuted] = original
    pub perm_fwd: Vec<usize>,
    /// precomputed Jacobian matrix
    pub jac: SparseColMat<usize, f64>,
    /// precomputed CSC indices for the links
    pub csc_indices: Vec<CSCIndex>,
    /// precomputed indices for the rows of the Jacobian matrix for each node
    pub node_rows: Vec<Option<usize>>,
    /// version of the topology of the network on which the solver was created
    pub topology_version: u32,
}

/// Mutable numerical storage, private to one worker. The solver and the
/// simulation plan are shared read-only between independent time steps.
pub(crate) struct SolveScratch {
    values: Vec<f64>,
    rhs: Vec<f64>,
    link_coefficients: ResistanceCoefficients,
    excess_flows: Vec<f64>,
    inflow: Vec<f64>,
    grounded_nodes: Vec<bool>,
    linear: LinearScratch,
}

impl HydraulicSolver {
    /// An island with even a small withdrawal draws its supply through
    /// the artificial conductance of closed links. The resulting large
    /// head offsets can affect flows outside the island.
    fn has_isolated_valve_demand(network: &Network) -> bool {
        // A check valve only supplies the downstream side. Build a directed
        // adjacency list once during symbolic analysis. An open valve at
        // low flow can have a conductance many orders of magnitude larger
        // than that of the closed links feeding its component.
        let n = network.nodes.len();
        let mut first = vec![None; n];
        let mut arcs = Vec::with_capacity(network.links.len() * 2);
        let mut add = |u: usize, v: usize| {
            arcs.push((v, first[u]));
            first[u] = Some(arcs.len() - 1);
        };
        let mut valves = Vec::new();
        for link in &network.links {
            let (u, v) = (link.start_node, link.end_node);
            if link.initial_status.is_closed()
                || network.nodes[u].disabled
                || network.nodes[v].disabled
            {
                continue;
            }
            add(u, v);
            match &link.link_type {
                LinkType::Pipe(p) if p.check_valve => continue,
                LinkType::Pump(_) => continue,
                LinkType::Valve(_) => valves.push(u),
                _ => {}
            }
            add(v, u);
        }
        let mut visited = vec![false; n];
        let mut stack = Vec::new();
        for (i, node) in network.nodes.iter().enumerate() {
            if node.is_fixed() && !node.disabled {
                stack.push(i);
            }
        }
        // First mark all supplied junctions. Then search only unsupplied
        // components containing an open valve for demand or emitters.
        for isolated in [false, true] {
            while let Some(i) = stack.pop() {
                if std::mem::replace(&mut visited[i], true) {
                    continue;
                }
                if isolated
                    && let NodeType::Junction(j) = &network.nodes[i].node_type
                    && (j.emitter_coefficient > 0. || j.demands.iter().any(|d| d.basedemand != 0.))
                {
                    return true;
                }
                let mut next = first[i];
                while let Some(edge) = next {
                    let (v, rest) = arcs[edge];
                    if !visited[v] {
                        stack.push(v);
                    }
                    next = rest;
                }
            }
            if !isolated {
                stack.append(&mut valves);
            }
        }
        false
    }

    pub fn new(network: &Network) -> Result<Self, SolverError> {
        // build the sparsity pattern and the global unknown-numbering map
        let node_to_unknown = build_unknown_numbering_map(network);
        let sparsity_pattern = build_sparsity_pattern(network, &node_to_unknown);
        // precompute the CSC indices for the links
        let csc_indices = map_links_to_csc_indices(network, &sparsity_pattern, &node_to_unknown);
        // precompute the indices for the rows of the Jacobian matrix for each node
        let node_rows = map_nodes_to_rows(network, &sparsity_pattern, &node_to_unknown);

        // Keep the public Jacobian template. Workers only allocate its values.
        let values = vec![0.0; sparsity_pattern.compute_nnz()];
        let jac = SparseColMat::new(sparsity_pattern.clone(), values);
        let symbolic_llt = if Self::has_isolated_valve_demand(network) {
            // Closed links can leave entire components with only a tiny
            // diagonal contribution anchoring their heads. In that case the
            // elimination order affects the reported heads.
            let edges = network.links.iter().filter_map(|l| {
                Some((node_to_unknown[l.start_node]?, node_to_unknown[l.end_node]?))
            });
            LinearSolver::with_network_order(&sparsity_pattern, edges)
        } else {
            LinearSolver::new(&sparsity_pattern)
        }
        .map_err(|e| SolverError::Factorization(e.to_string()))?;
        let perm_fwd = symbolic_llt.permutation().to_vec();

        Ok(Self {
            node_to_unknown,
            sparsity_pattern,
            symbolic_llt,
            perm_fwd,
            jac,
            csc_indices,
            node_rows,
            topology_version: network.topology_version,
        })
    }

    /// Solve the network for a single timestep using the Global Gradient Algorithm (Todini & Pilati, 1987).
    /// Takes a solver state and returns a new state after convergence.
    pub fn solve(
        &self,
        network: &Network,
        state: &SolverState,
    ) -> Result<SolverState, SolverError> {
        self.check_versions(network, state)?;
        let plan = SolvePlan::new(self, network);
        let mut state = state.clone();
        self.solve_step(network, &mut state, &plan, &mut self.scratch())?;
        Ok(state)
    }

    pub(crate) fn check_versions(
        &self,
        network: &Network,
        state: &SolverState,
    ) -> Result<(), SolverError> {
        if network.topology_version != self.topology_version {
            return Err(SolverError::StaleTopology);
        }
        if network.properties_version != state.properties_version {
            return Err(SolverError::StaleProperties);
        }
        Ok(())
    }

    pub(crate) fn scratch(&self) -> SolveScratch {
        SolveScratch {
            values: vec![0.0; self.sparsity_pattern.compute_nnz()],
            rhs: vec![0.0; self.sparsity_pattern.nrows()],
            link_coefficients: ResistanceCoefficients::new(self.csc_indices.len()),
            inflow: vec![0.; self.sparsity_pattern.nrows()],
            excess_flows: vec![0.0; self.node_to_unknown.len()],
            grounded_nodes: vec![false; self.node_to_unknown.len()],
            linear: self.symbolic_llt.scratch(),
        }
    }

    /// The caller checks versions before preparing a run. Within a run the
    /// network is immutable, even when controls change the working state.
    pub(crate) fn solve_step(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        scratch: &mut SolveScratch,
    ) -> Result<(), SolverError> {
        let SolveScratch {
            values,
            rhs,
            link_coefficients,
            excess_flows,
            inflow,
            grounded_nodes,
            linear,
        } = scratch;
        grounded_nodes.fill(false);
        let mut has_grounded_nodes = false;

        // Adaptive under-relaxation: full Newton steps while residuals fall,
        // damp when the relative change starts increasing (limit cycles).
        let mut damping_factor = 1.0;
        let mut prev_rel_change = f64::INFINITY;

        let mut next_check = network.options.check_frequency;
        'gga: for iteration in 1..=network.options.max_trials {
            values.fill(0.0);
            rhs.fill(0.0);

            if network.contains_pressure_control_valve {
                Self::calculate_excess_flows(network, state, plan, excess_flows);
            }

            self.assemble_prepared(
                network,
                state,
                plan,
                values,
                rhs,
                link_coefficients,
                excess_flows,
                inflow,
            );
            if has_grounded_nodes {
                self.grounded_node_contributions(values, grounded_nodes);
            }

            match self.symbolic_llt.solve(values, rhs, linear) {
                Ok(()) => {}
                Err(LltError::Numeric(NonPositivePivot { index })) => {
                    let node = plan.unknowns[self.perm_fwd[index - 1]];
                    if self.fix_bad_valve(network, node, &mut state.statuses) {
                        continue 'gga;
                    }
                    if grounded_nodes[node] {
                        let err = SolverError::SingularMatrix {
                            node_id: network.nodes[node].id.clone(),
                        };
                        error!("{}", err);
                        return Err(err);
                    }
                    warn!(
                        "Grounding node '{}' with virtual reservoir (elevation 0) to fix singular matrix",
                        network.nodes[node].id
                    );
                    grounded_nodes[node] = true;
                    has_grounded_nodes = true;
                    continue 'gga;
                }
                Err(e) => {
                    return Err(SolverError::Factorization(e.to_string()));
                }
            };

            let coefficients = &*link_coefficients;

            for (&node, &head) in plan.unknowns.iter().zip(rhs.iter()) {
                state.heads[node] = head;
            }

            let mut stats = self.update_links(network, state, plan, coefficients, damping_factor);
            self.update_emitter_flows(network, state, &mut stats, damping_factor, &plan.emitters);

            if network.options.demand_model == DemandModel::PDA {
                self.update_demand_flows(network, state, &mut stats, damping_factor);
            }

            // Apply damping to attempt to stabilize the solution
            let rel_change = stats.relative_change(&network.options);
            // Only apply damping if the relative change is increasing and the relative change is below the damping limit option
            if rel_change > prev_rel_change && rel_change < network.options.damping_limit {
                // residual increased near convergence: damp subsequent steps
                damping_factor = (damping_factor * 0.5).max(0.25);
            } else if rel_change < prev_rel_change * 0.5 {
                // strong improvement: restore full Newton steps
                damping_factor = 1.0;
            } else if rel_change < prev_rel_change {
                // mild improvement: ease back toward full steps
                damping_factor = (damping_factor * 1.2).min(1.0);
            }
            // update the previous relative change
            prev_rel_change = rel_change;

            debug!(
                ">> Iteration {}: Relative change: {:.6}, Status changed: {}, damping factor: {:.3}",
                iteration, rel_change, stats.status_changed, damping_factor
            );
            debug!(
                ">>>> Max flow change: {:.6} for link {}",
                stats.max_dq_converted(&network.options),
                network.links[stats.max_dq_index].id
            );

            let max_flow_change = network.options.max_flow_change.unwrap_or(BIG_VALUE);

            let converged = rel_change <= network.options.accuracy
                && stats.max_dq_converted(&network.options) <= max_flow_change;
            let check =
                converged || (iteration == next_check && iteration <= network.options.max_check);
            if check {
                next_check = iteration.saturating_add(network.options.check_frequency);
                stats.status_changed |= Self::check_links(network, state, plan);
            }
            if converged && !stats.status_changed {
                if self.apply_pressure_controls(network, state) {
                    continue 'gga;
                }

                if log::log_enabled!(log::Level::Debug) {
                    let balance = self.flow_balance(network, &state.demands, &state.flows);
                    debug!(
                        "Converged in {} iterations: Error = {:.4}, Supply = {:.4}, Demand = {:.4}",
                        iteration, balance.error, balance.total_supply, balance.total_demand
                    );
                }
                if network.options.demand_model == DemandModel::PDA {
                    // Tank inflows were just computed at the status check.
                    for &i in &plan.unknowns {
                        state.demands[i] = state.demand_flows[i];
                    }
                }
                for (demand, emitter) in state.demands.iter_mut().zip(&state.emitter_flows) {
                    *demand += emitter;
                }

                return Ok(());
            }
        }
        Err(SolverError::MaxIterations {
            max_trials: network.options.max_trials,
        })
    }

    fn calculate_excess_flows(
        network: &Network,
        state: &SolverState,
        plan: &SolvePlan,
        excess_flows: &mut [Cfs],
    ) {
        let demands = if network.options.demand_model == DemandModel::PDA {
            &state.demand_flows
        } else {
            &state.demands
        };
        for ((excess, &emitter), &demand) in excess_flows
            .iter_mut()
            .zip(&state.emitter_flows)
            .zip(demands)
        {
            *excess = -emitter - demand;
        }
        // The plan holds both endpoint indices without the full link data.
        for (link, &q) in plan.endpoints.iter().zip(&state.flows) {
            excess_flows[link.start] -= q;
            excess_flows[link.end] += q;
        }
    }

    /// Update links and gather iteration statistics.
    /// `omega` is an under-relaxation factor applied to the Newton flow step.
    fn update_links(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        coefficients: &ResistanceCoefficients,
        damping_factor: f64,
    ) -> IterationStatistics {
        let mut stats = IterationStatistics::default();

        for (i, endpoints) in plan.endpoints.iter().enumerate() {
            if endpoints.disabled {
                state.flows[i] = 0.0;
                continue;
            }

            let dh = state.heads[endpoints.start] - state.heads[endpoints.end];
            let g_inv = coefficients.g_inv[i];
            let y = coefficients.y[i];

            // calculate the (possibly under-relaxed) flow change
            let dq = damping_factor * (-g_inv).mul_add(dh, y);

            // update the maximum flow change
            if dq.abs() > stats.max_dq {
                stats.max_dq = dq.abs();
                stats.max_dq_index = i;
            }

            // update the link flow
            state.flows[i] -= dq;

            // Only pressure valves are checked on every iteration.
            if endpoints.pressure_valve && state.statuses[i] != LinkStatus::TempClosed {
                let link = &network.links[i];
                let new_status = link.update_status(&StatusInputs {
                    setting: state.settings[i],
                    status: state.statuses[i],
                    flow: state.flows[i],
                    head_upstream: state.heads[link.start_node],
                    head_downstream: state.heads[link.end_node],
                    elevation_upstream: network.nodes[link.start_node].elevation,
                    elevation_downstream: network.nodes[link.end_node].elevation,
                });

                if let Some(status) = new_status {
                    stats.status_changed = true;
                    debug!(
                        "<yellow>Status changed for link {} from {:?} to {:?}</>",
                        link.id, state.statuses[i], status
                    );
                    state.statuses[i] = status;
                }
            }

            // update the sum of the flow changes and the sum of the flows
            stats.sum_dq += dq.abs();
            stats.sum_q += state.flows[i].abs();
        }
        stats
    }

    /// Update emitter flows and update iteration statistics
    fn update_emitter_flows(
        &self,
        network: &Network,
        state: &mut SolverState,
        stats: &mut IterationStatistics,
        damping_factor: f64,
        emitters: &[usize],
    ) {
        for &i in emitters {
            let node = &network.nodes[i];
            if let NodeType::Junction(junction) = &node.node_type {
                let dh = state.heads[i] - node.elevation;
                let (g_inv, y) = junction
                    .emitter_coefficients(state.emitter_flows[i], network.options.emitter_exponent);
                let dq = damping_factor * (y - dh) * g_inv;
                state.emitter_flows[i] -= dq;
                stats.sum_dq += dq.abs();
                stats.sum_q += state.emitter_flows[i].abs();
                if dq.abs() > stats.max_dq {
                    stats.max_dq = dq.abs();
                }
            }
        }
    }

    /// Update demand flows and update iteration statistics
    fn update_demand_flows(
        &self,
        network: &Network,
        state: &mut SolverState,
        stats: &mut IterationStatistics,
        damping_factor: f64,
    ) {
        let options = &network.options;

        let dp = (options.required_pressure - options.minimum_pressure).max(PDA_MIN_DIFF);
        let n = 1.0 / options.pressure_exponent;

        for (i, node) in network.nodes.iter().enumerate() {
            if node.disabled {
                continue;
            }
            if let NodeType::Junction(junction) = &node.node_type
                && state.demands[i] > 0.0
            {
                let (g_inv, y) =
                    junction.demand_coefficients(state.demand_flows[i], state.demands[i], dp, n);

                let dh = state.heads[i] - node.elevation - options.minimum_pressure;
                let dq = damping_factor * (y - dh) * g_inv;

                state.demand_flows[i] -= dq;
                stats.sum_dq += dq.abs();
                stats.sum_q += state.demand_flows[i].abs();
                if dq.abs() > stats.max_dq {
                    stats.max_dq = dq.abs();
                }
            } else {
                // preserve demands for tanks and reservoirs
                state.demand_flows[i] = state.demands[i];
            }
        }
    }

    /// Apply pressure controls to the state
    /// Returns true if any pressure controls were applied
    fn apply_pressure_controls(&self, network: &Network, state: &mut SolverState) -> bool {
        let mut changed = false;

        for control in &network.controls {
            if matches!(
                control.condition,
                ControlCondition::LowPressure { .. } | ControlCondition::HighPressure { .. }
            ) {
                let active = control.is_active(state, network, 0, 0);
                if active {
                    changed = changed || control.activate(state, network);
                }
            }
        }
        changed
    }

    // EPANET checks pipe direction periodically and once more before accepting
    // convergence. A status change requires a fresh hydraulic iteration.
    fn check_links(network: &Network, state: &mut SolverState, plan: &SolvePlan) -> bool {
        let mut changed = false;
        for &i in &plan.tanks {
            state.demands[i] = 0.;
        }
        for &i in &plan.status_checks {
            let link = &plan.endpoints[i];
            let dh = state.heads[link.start] - state.heads[link.end];
            let flow = state.flows[i];
            let old = state.statuses[i];
            let mut new = match old {
                LinkStatus::TempClosed | LinkStatus::Xhead => LinkStatus::Open,
                other => other,
            };
            match &network.links[i].link_type {
                LinkType::Pipe(pipe) if pipe.check_valve => {
                    if dh < -H_TOL || flow < -Q_TOL {
                        new = LinkStatus::Closed;
                    } else if dh > H_TOL {
                        new = LinkStatus::Open;
                    }
                }
                LinkType::Pump(pump) if !new.is_closed() && state.settings[i] > 0. => {
                    if let Some(curve) = &pump.head_curve
                        && -dh > curve.statistics.h_max * state.settings[i].powi(2) + H_TOL
                    {
                        new = LinkStatus::Xhead;
                    }
                }
                _ => {}
            }
            for (node, q) in [(link.start, -flow), (link.end, flow)] {
                let NodeType::Tank(tank) = &network.nodes[node].node_type else {
                    continue;
                };
                if !old.is_closed() {
                    state.demands[node] += q;
                }
                let full = state.heads[node] >= tank.elevation + tank.max_level && !tank.overflow;
                let empty = state.heads[node] <= tank.elevation + tank.min_level;
                if !new.is_closed() && ((full && q > 0.) || (empty && q < 0.)) {
                    new = LinkStatus::TempClosed;
                }
            }
            changed |= new != old;
            state.statuses[i] = new;
        }
        changed
    }

    /// Fix a bad control (PSV/PRV) valve by setting its status to Closed
    fn fix_bad_valve(
        &self,
        network: &Network,
        node_index: usize,
        statuses: &mut [LinkStatus],
    ) -> bool {
        for (i, link) in network.links.iter().enumerate() {
            if link.start_node != node_index && link.end_node != node_index {
                continue;
            }
            if let LinkType::Valve(valve) = &link.link_type
                && (valve.valve_type == ValveType::PSV || valve.valve_type == ValveType::PRV)
                && statuses[i] == LinkStatus::Active
            {
                debug!("Fixing bad valve for node index: {}", node_index);
                statuses[i] = LinkStatus::XPressure;
                return true;
            }
        }
        false
    }

    /// Calculate the flow balance error
    fn flow_balance(&self, network: &Network, demands: &[Cfs], flows: &[Cfs]) -> FlowBalance {
        let sum_demand: Cfs = demands.iter().sum();

        let mut sum_supply: Cfs = 0.0;
        for (i, link) in network.links.iter().enumerate() {
            if !matches!(
                network.nodes[link.end_node].node_type,
                NodeType::Junction { .. }
            ) {
                sum_supply -= flows[i];
            }
            if !matches!(
                network.nodes[link.start_node].node_type,
                NodeType::Junction { .. }
            ) {
                sum_supply += flows[i];
            }
        }
        let error = sum_demand - sum_supply;
        FlowBalance {
            total_demand: sum_demand,
            total_supply: sum_supply,
            error,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulation::Simulation;

    #[test]
    fn only_a_forward_check_valve_can_supply_an_island() {
        let mut network = Simulation::from_file("tests/closed-branch.inp")
            .unwrap()
            .network;
        assert!(HydraulicSolver::has_isolated_valve_demand(&network));
        let check = network.link_map["Check"];
        let source = network.node_map["Source"];
        let near = network.node_map["Near"];
        network.links[check].end_node = near;
        assert!(!HydraulicSolver::has_isolated_valve_demand(&network));
        network.links[check].end_node = source;
        network.links[check].start_node = near;
        assert!(HydraulicSolver::has_isolated_valve_demand(&network));
    }
}
