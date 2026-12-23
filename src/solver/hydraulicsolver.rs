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

use crate::constants::{BIG_VALUE, PDA_MIN_DIFF, Q_ZERO};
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
        if self.sum_q > 2.0 * options.accuracy {
            self.sum_dq / (self.sum_q + Q_ZERO)
        } else {
            self.sum_dq
        }
    }
    pub fn max_dq_converted(&self, options: &SimulationOptions) -> Cfs {
        self.max_dq * options.flow_units.per_cfs()
    }

    #[inline]
    pub(super) fn converged(&self, relative_change: f64, options: &SimulationOptions) -> bool {
        relative_change < options.accuracy
            && !self.status_changed
            && self.max_dq_converted(options) < options.max_flow_change.unwrap_or(BIG_VALUE)
    }
}

/// Under-relaxation state for one hydraulic solve. Reports in the same
/// vector can converge at different rates and each has its own history.
pub(super) struct Damping {
    pub factor: f64,
    previous: f64,
}

impl Damping {
    pub(super) fn new() -> Self {
        Self {
            factor: 1.0,
            previous: f64::INFINITY,
        }
    }

    pub(super) fn update(&mut self, rel_change: f64, options: &SimulationOptions) {
        if rel_change > self.previous && rel_change < options.damping_limit {
            // residual increased near convergence: damp subsequent steps
            self.factor = (self.factor * 0.5).max(0.25);
        } else if rel_change < self.previous * 0.5 {
            // strong improvement: restore full Newton steps
            self.factor = 1.0;
        } else if rel_change < self.previous {
            // mild improvement: ease back toward full steps
            self.factor = (self.factor * 1.2).min(1.0);
        }
        // update the previous relative change
        self.previous = rel_change;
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
    /// AMD fill-reducing permutation: perm_fwd[permuted] = original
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
    reduced: Option<super::reduction::Workspace<f64>>,
    values: Vec<f64>,
    rhs: Vec<f64>,
    link_coefficients: ResistanceCoefficients,
    excess_flows: Vec<f64>,
    grounded_nodes: Vec<bool>,
    linear: LinearScratch,
}

/// Independent DDA reports start with identical flows and settings. For
/// pipes and throttle valves this gives the same first Jacobian, even when
/// reservoir heads or demands change. Subsequent iterations are independent.
pub(crate) struct SharedStart {
    pub(super) coefficients: ResistanceCoefficients,
    pub(super) factor: Vec<f64>,
}

impl HydraulicSolver {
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
        let times = &network.options.time_options;
        let symbolic_llt =
            LinearSolver::new(&sparsity_pattern, times.duration >= times.report_timestep)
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
        self.solve_step(network, &mut state, &plan, &mut self.scratch(), None)?;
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
            reduced: None,
            values: vec![0.0; self.sparsity_pattern.compute_nnz()],
            rhs: vec![0.0; self.sparsity_pattern.nrows()],
            link_coefficients: ResistanceCoefficients::new(self.csc_indices.len()),
            excess_flows: vec![0.0; self.node_to_unknown.len()],
            grounded_nodes: vec![false; self.node_to_unknown.len()],
            linear: self.symbolic_llt.scratch(),
        }
    }

    pub(crate) fn shared_start(
        &self,
        network: &Network,
        initial: &mut SolverState,
        plan: &SolvePlan,
    ) -> Option<SharedStart> {
        if network.options.demand_model != DemandModel::DDA
            || !plan.emitters.is_empty()
            || plan.endpoints.iter().any(|link| !link.passive)
        {
            return None;
        }
        let mut scratch = self.scratch();
        self.assemble_prepared(
            network,
            initial,
            plan,
            &mut scratch.values,
            &mut scratch.rhs,
            &mut scratch.link_coefficients,
            &scratch.excess_flows,
        );
        // Fall back to the ordinary iteration for singular matrices. It
        // handles pinning and valve status changes for each report.
        let factor = self
            .symbolic_llt
            .factor(&scratch.values, &scratch.rhs, scratch.linear)?;
        Some(SharedStart {
            coefficients: scratch.link_coefficients,
            factor,
        })
    }

    fn solve_shared_start(
        &self,
        start: &SharedStart,
        plan: &SolvePlan,
        state: &SolverState,
        rhs: &mut [f64],
        linear: &mut LinearScratch,
    ) {
        // Reassemble only the right-hand side, in the same order as
        // link_contributions, including connections to patterned reservoirs.
        let coeff = &start.coefficients;
        rhs.fill(0.0);
        for (i, link) in plan.endpoints.iter().enumerate() {
            if link.disabled {
                continue;
            }
            link.add_rhs(
                rhs,
                &self.node_to_unknown,
                &state.heads,
                state.flows[i] - coeff.y[i],
                coeff.g_inv[i],
            );
        }
        for (entry, &i) in rhs.iter_mut().zip(&plan.unknowns) {
            *entry -= state.demands[i];
        }
        self.symbolic_llt.solve_factored(&start.factor, rhs, linear);
    }

    /// The caller checks versions before preparing a run. Within a run the
    /// network is immutable, even when controls change the working state.
    pub(crate) fn solve_step(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        scratch: &mut SolveScratch,
        shared_start: Option<&SharedStart>,
    ) -> Result<(), SolverError> {
        let SolveScratch {
            reduced,
            values,
            rhs,
            link_coefficients,
            excess_flows,
            grounded_nodes,
            linear,
        } = scratch;
        grounded_nodes.fill(false);
        let mut has_grounded_nodes = false;

        // Adaptive under-relaxation: full Newton steps while residuals fall,
        // damp when the relative change starts increasing (limit cycles).
        let mut damping = Damping::new();

        let mut reduction = plan.reduction.as_ref().map(|r| {
            let work = r.prepare(reduced, state.demands.len(), |i| state.demands[i]);
            (r, work)
        });
        'gga: for iteration in 1..=network.options.max_trials {
            let start = shared_start.filter(|_| iteration == 1);
            let solved = start.is_none()
                && !has_grounded_nodes
                && reduction.as_mut().is_some_and(|(r, w)| {
                    let ResistanceCoefficients { g_inv, y } = link_coefficients;
                    r.coefficients::<f64, 1>(plan, state, &state.flows, g_inv, y);
                    r.solve(w, &mut state.heads, &state.flows, g_inv, y)
                });
            let coefficients = if solved {
                &*link_coefficients
            } else if let Some(start) = start {
                self.solve_shared_start(start, plan, state, rhs, linear);
                &start.coefficients
            } else {
                values.fill(0.0);
                rhs.fill(0.0);

                if !plan.pressure_balances.is_empty() {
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

                &*link_coefficients
            };

            if !solved {
                for (&node, &head) in plan.unknowns.iter().zip(rhs.iter()) {
                    state.heads[node] = head;
                }
            }

            let damping_factor = damping.factor;
            let mut stats = self.update_links(network, state, plan, coefficients, damping_factor);
            self.update_emitter_flows(network, state, &mut stats, damping_factor, &plan.emitters);
            self.update_tank_links(network, state, &plan.tanks);

            if network.options.demand_model == DemandModel::PDA {
                self.update_demand_flows(network, state, &mut stats, damping_factor);
            }

            let rel_change = stats.relative_change(&network.options);
            damping.update(rel_change, &network.options);
            debug!(
                ">> Iteration {}: Relative change: {:.6}, Status changed: {}, damping factor: {:.3}",
                iteration, rel_change, stats.status_changed, damping.factor
            );
            debug!(
                ">>>> Max flow change: {:.6} for link {}",
                stats.max_dq_converted(&network.options),
                network.links[stats.max_dq_index].id
            );

            if stats.converged(rel_change, &network.options) {
                // if pressure controls are active, apply them and continue the iteration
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
                    state.demands.copy_from_slice(&state.demand_flows);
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
        for balance in &plan.pressure_balances {
            let node = balance.node;
            let mut excess = -state.emitter_flows[node] - demands[node];
            for &(link, incoming) in &balance.incident {
                if incoming {
                    excess += state.flows[link];
                } else {
                    excess -= state.flows[link];
                }
            }
            excess_flows[node] = excess;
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
            let dq = damping_factor * (y - g_inv * dh);

            // update the maximum flow change
            if dq.abs() > stats.max_dq {
                stats.max_dq = dq.abs();
                stats.max_dq_index = i;
            }

            // update the link flow
            state.flows[i] -= dq;

            // Pipes only reopen after a temporary closure. Throttle valves
            // never change status here. Other devices use the full status check.
            if !endpoints.passive || state.statuses[i] == LinkStatus::TempClosed {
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
                    if state.statuses[i] != LinkStatus::TempClosed
                        && state.statuses[i] != LinkStatus::Xhead
                    {
                        stats.status_changed = true;
                    }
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

    /// Update the links connected to tanks and gather flow balance into/out of tanks
    fn update_tank_links(&self, network: &Network, state: &mut SolverState, tanks: &[usize]) {
        for &tank_index in tanks {
            let node = &network.nodes[tank_index];
            if let NodeType::Tank(tank) = &node.node_type {
                state.demands[tank_index] = 0.0;
                let fill_closed =
                    state.heads[tank_index] >= tank.elevation + tank.max_level && !tank.overflow;
                let empty_closed = state.heads[tank_index] <= tank.elevation + tank.min_level;

                for link_index in &tank.links_to {
                    state.demands[tank_index] += state.flows[*link_index];
                    if fill_closed && state.flows[*link_index] > 0.0 {
                        state.statuses[*link_index] = LinkStatus::TempClosed;
                    }
                    if empty_closed && state.flows[*link_index] < 0.0 {
                        state.statuses[*link_index] = LinkStatus::TempClosed;
                    }
                }
                for link_index in &tank.links_from {
                    state.demands[tank_index] -= state.flows[*link_index];
                    if fill_closed && state.flows[*link_index] < 0.0 {
                        state.statuses[*link_index] = LinkStatus::TempClosed;
                    }
                    if empty_closed && state.flows[*link_index] > 0.0 {
                        state.statuses[*link_index] = LinkStatus::TempClosed;
                    }
                }
            }
        }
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

    #[test]
    fn valve_balances_match_full_accumulation_in_both_demand_models() {
        let mut network = Network::from_file("tests/valves2.inp").unwrap();
        let solver = HydraulicSolver::new(&network).unwrap();
        let plan = SolvePlan::new(&solver, &network);
        let mut state = SolverState::new_with_initial_values(&network);
        let nodes = [network.node_map["PRV-o"], network.node_map["7"]];
        assert_eq!(plan.pressure_balances.len(), nodes.len());
        for (i, q) in state.flows.iter_mut().enumerate() {
            *q = (i as f64 - 5.0) / 3.0;
        }
        state.demands.fill(0.52);
        state.demand_flows.fill(0.23);
        state.emitter_flows.fill(0.17);
        for model in [DemandModel::DDA, DemandModel::PDA] {
            network.options.demand_model = model;
            let mut actual = vec![f64::NAN; network.nodes.len()];
            HydraulicSolver::calculate_excess_flows(&network, &state, &plan, &mut actual);
            for (i, &value) in actual.iter().enumerate() {
                if !nodes.contains(&i) {
                    assert!(value.is_nan());
                    continue;
                }
                let mut expected = -state.emitter_flows[i]
                    - if network.options.demand_model == DemandModel::PDA {
                        state.demand_flows[i]
                    } else {
                        state.demands[i]
                    };
                for (link, &flow) in network.links.iter().zip(&state.flows) {
                    if link.start_node == i {
                        expected -= flow;
                    }
                    if link.end_node == i {
                        expected += flow;
                    }
                }
                assert_eq!(value.to_bits(), expected.to_bits());
            }
        }
    }
}
