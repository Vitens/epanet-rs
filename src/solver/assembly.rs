//! Assembly of the Jacobian matrix and right-hand side vector for the GGA system.

use super::lanes::Lanes;
use crate::constants::{PDA_MIN_DIFF, SMALL_VALUE};
use crate::model::link::{CoefficientInputs, LinkTrait, LinkType};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::DemandModel;
use crate::model::valve::ValveType;
use crate::solver::hydraulicsolver::HydraulicSolver;
use crate::solver::matrix::ResistanceCoefficients;
use crate::solver::plan::{Endpoints, InteriorLink, SolvePlan};
use crate::solver::state::SolverState;

impl InteriorLink {
    #[inline]
    pub(super) fn accumulate<T: Lanes>(
        &self,
        values: &mut [T],
        rhs: &mut [T],
        residual: T,
        g_inv: T,
    ) {
        values[self.diag_u as usize] += g_inv;
        rhs[self.u as usize] -= residual;
        values[self.diag_v as usize] += g_inv;
        rhs[self.v as usize] += residual;
        values[self.off_diag as usize] -= g_inv;
    }
}

impl Endpoints {
    /// Called only for enabled links. An unnumbered endpoint is then a
    /// fixed head and its matrix term moves to the right-hand side.
    #[inline]
    pub(super) fn add_rhs<T: Lanes>(
        &self,
        rhs: &mut [T],
        unknowns: &[Option<usize>],
        heads: &[T],
        residual: T,
        g_inv: T,
    ) {
        let u = unknowns[self.start];
        let v = unknowns[self.end];
        if let Some(row) = u {
            rhs[row] -= residual;
            if v.is_none() {
                rhs[row] += g_inv * heads[self.end];
            }
        }
        if let Some(row) = v {
            rhs[row] += residual;
            if u.is_none() {
                rhs[row] += g_inv * heads[self.start];
            }
        }
    }
}

impl HydraulicSolver {
    // Assemble the Jacobian matrix and the right-hand side vector for the system of equations
    // First assemble the contributions from the links
    // Then assemble the contributions from the emitters (virtual links)
    #[allow(clippy::too_many_arguments)]
    pub fn assemble_jacobian(
        &self,
        network: &Network,
        state: &mut SolverState,
        values: &mut [f64],
        rhs: &mut [f64],
        link_coefficients: &mut ResistanceCoefficients,
        excess_flows: &[f64],
        grounded_nodes: &[bool],
    ) {
        let plan = SolvePlan::new(self, network);
        self.assemble_prepared(
            network,
            state,
            &plan,
            values,
            rhs,
            link_coefficients,
            excess_flows,
        );
        self.grounded_node_contributions(values, grounded_nodes);
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn assemble_prepared(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        values: &mut [f64],
        rhs: &mut [f64],
        link_coefficients: &mut ResistanceCoefficients,
        excess_flows: &[f64],
    ) {
        self.link_contributions(
            network,
            state,
            plan,
            values,
            rhs,
            link_coefficients,
            excess_flows,
        );
        self.emitter_contributions(network, state, values, rhs, &plan.emitters);
        // if Pressure Dependent Analysis, assemble the contributions from the pressure dependent demand
        if network.options.demand_model == DemandModel::PDA {
            self.demand_contributions(network, state, values, rhs);
        }

        let demands = if network.options.demand_model == DemandModel::PDA {
            &state.demand_flows
        } else {
            &state.demands
        };
        for (entry, &i) in rhs.iter_mut().zip(&plan.unknowns) {
            *entry -= demands[i];
        }
    }

    /// For nodes grounded to a virtual reservoir at elevation 0, add a small
    /// conductance (SMALL_VALUE) to the diagonal. This effectively pins the head
    /// at 0, equivalent to a direct connection to a reservoir, making the matrix
    /// non-singular for disconnected or ill-conditioned sub-networks.
    pub(super) fn grounded_node_contributions(&self, values: &mut [f64], grounded_nodes: &[bool]) {
        for (i, &grounded) in grounded_nodes.iter().enumerate() {
            if grounded && let Some(row) = self.node_rows[i] {
                values[row] += SMALL_VALUE;
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn link_contributions(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        values: &mut [f64],
        rhs: &mut [f64],
        link_coefficients: &mut ResistanceCoefficients,
        excess_flows: &[f64],
    ) {
        // viscosity is a global option, compute it once per assembly
        let viscosity = network.options.kinematic_viscosity();

        crate::model::pipe::PipeLoss::batch::<1>(
            &plan.batched_pipes,
            &state.resistances,
            &state.statuses,
            |i, _| state.flows[i],
            |i, _, coeff| (link_coefficients.g_inv[i], link_coefficients.y[i]) = coeff,
        );
        // Preserve the original accumulation order, including parallel pipes.
        for (i, prepared) in plan.interior.iter().enumerate() {
            if let Some(p) = prepared {
                let q = state.flows[i];
                if let Some(loss) = p.loss {
                    (link_coefficients.g_inv[i], link_coefficients.y[i]) = loss.coefficients(
                        q,
                        state.resistances[i],
                        state.settings[i],
                        state.statuses[i],
                    );
                }
                let g_inv = link_coefficients.g_inv[i];
                let y = link_coefficients.y[i];
                p.accumulate(values, rhs, q - y, g_inv);
                continue;
            }

            let link = &network.links[i];
            if plan.endpoints[i].disabled {
                continue;
            }

            let q = state.flows[i];
            let csc_index = &self.csc_indices[i];
            let mut coefficients = link.coefficients(&CoefficientInputs {
                q,
                resistance: state.resistances[i],
                setting: state.settings[i],
                status: state.statuses[i],
                excess_flow_upstream: excess_flows[link.start_node],
                excess_flow_downstream: excess_flows[link.end_node],
                elevation_upstream: network.nodes[link.start_node].elevation,
                elevation_downstream: network.nodes[link.end_node].elevation,
                viscosity,
            });

            if let LinkType::Valve(valve) = &link.link_type
                && valve.valve_type == ValveType::GPV
                && let Some(curve) = &valve.gpv_curve
                && !curve.bidirectional
            {
                // A segment of a mirrored head-loss curve can extrapolate past
                // zero and predict reverse flow even under a forward head drop
                // (or vice versa). In that case use the secant through the origin
                // and (q, h(q)). This keeps the head loss at q and gives the
                // next flow the same sign as the new head drop.
                let head_drop = state.heads[link.start_node] - state.heads[link.end_node];
                let trial_flow = q - coefficients.y + coefficients.g_inv * head_drop;
                if q * trial_flow < 0.0 && head_drop * trial_flow <= 0.0 {
                    // y = h(q) * g_inv, so the secant conductance is q / h(q).
                    coefficients.g_inv *= q / coefficients.y;
                    coefficients.y = q;
                }
            }

            link_coefficients.g_inv[i] = coefficients.g_inv;
            link_coefficients.y[i] = coefficients.y;

            // update the status of the link if it has a new status
            if let Some(status) = coefficients.new_status {
                state.statuses[i] = status;
            }

            // Get the CSC indices for the start and end nodes
            let u = self.node_to_unknown[link.start_node];
            let v = self.node_to_unknown[link.end_node];

            plan.endpoints[i].add_rhs(
                rhs,
                &self.node_to_unknown,
                &state.heads,
                q - coefficients.y,
                coefficients.g_inv,
            );
            if let Some(diag) = csc_index.diag_u {
                values[diag] += coefficients.g_inv;
            }
            if let Some(diag) = csc_index.diag_v {
                values[diag] += coefficients.g_inv;
            }
            if let Some(off_diag) = csc_index.off_diag {
                values[off_diag] -= coefficients.g_inv;
            }

            // apply the upstream/downstream modifications to the nodes (for PSV/PRV valves)
            if let Some(upstream_modification) = coefficients.upstream_modification {
                rhs[u.unwrap()] += upstream_modification.rhs_add;
                values[csc_index.diag_u.unwrap()] += upstream_modification.diagonal_add;
            }

            if let Some(downstream_modification) = coefficients.downstream_modification {
                rhs[v.unwrap()] += downstream_modification.rhs_add;
                values[csc_index.diag_v.unwrap()] += downstream_modification.diagonal_add;
            }
        }
    }

    fn emitter_contributions(
        &self,
        network: &Network,
        state: &mut SolverState,
        values: &mut [f64],
        rhs: &mut [f64],
        emitters: &[usize],
    ) {
        for &i in emitters {
            let node = &network.nodes[i];
            if let NodeType::Junction(junction) = &node.node_type {
                // get the index for the diagonal entry in the Jacobian matrix
                let row = self.node_rows[i].unwrap();
                // get the index for the unknown node in the RHS vector
                let idx = self.node_to_unknown[i].unwrap();

                let (g_inv, y) = junction
                    .emitter_coefficients(state.emitter_flows[i], network.options.emitter_exponent);
                // update RHS
                rhs[idx] += (y + node.elevation) * g_inv - state.emitter_flows[i];
                // update matrix diagonal
                values[row] += g_inv;
            }
        }
    }

    fn demand_contributions(
        &self,
        network: &Network,
        state: &mut SolverState,
        values: &mut [f64],
        rhs: &mut [f64],
    ) {
        let options = &network.options;

        // Get demand function parameters
        let dp = (options.required_pressure - options.minimum_pressure).max(PDA_MIN_DIFF);
        let n = 1.0 / options.pressure_exponent;

        // Iterate over all junctions
        for (i, node) in network.nodes.iter().enumerate() {
            // skip disabled nodes
            if node.disabled {
                continue;
            }

            if let NodeType::Junction(junction) = &node.node_type {
                // only consider junctions with a positive demand
                if state.demands[i] > 0.0 {
                    // get the index for the diagonal entry in the Jacobian matrix
                    let row = self.node_rows[i].unwrap();
                    // get the index for the unknown node in the RHS vector
                    let idx = self.node_to_unknown[i].unwrap();
                    // get coefficients for the demand function
                    let (g_inv, y) = junction.demand_coefficients(
                        state.demand_flows[i],
                        state.demands[i],
                        dp,
                        n,
                    );

                    if (1.0 / g_inv) > 0.0 {
                        // update RHS
                        rhs[idx] += (y + node.elevation + options.minimum_pressure) * g_inv;
                        // update matrix diagonal
                        values[row] += g_inv;
                    }
                }
            }
        }
    }
}
