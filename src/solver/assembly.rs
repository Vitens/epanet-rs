//! Assembly of the Jacobian matrix and right-hand side vector for the GGA system.

use crate::constants::{PDA_MIN_DIFF, SMALL_VALUE};
use crate::model::link::{CoefficientInputs, LinkTrait, LinkType};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::DemandModel;
use crate::model::valve::ValveType;
use crate::solver::hydraulicsolver::HydraulicSolver;
use crate::solver::matrix::ResistanceCoefficients;
use crate::solver::plan::{Endpoints, SolvePlan};
use crate::solver::state::SolverState;

impl Endpoints {
    /// Called only for enabled links. An unnumbered endpoint is then a
    /// fixed head and its matrix term moves to the right-hand side.
    #[inline]
    pub(super) fn add_rhs(
        &self,
        rhs: &mut [f64],
        unknowns: &[Option<usize>],
        heads: &[f64],
        y: f64,
        g_inv: f64,
    ) {
        let u = unknowns[self.start];
        let v = unknowns[self.end];
        if let Some(row) = u {
            rhs[row] += y;
            if v.is_none() {
                rhs[row] = g_inv.mul_add(heads[self.end], rhs[row]);
            }
        }
        if let Some(row) = v {
            if u.is_none() {
                rhs[row] = g_inv.mul_add(heads[self.start], rhs[row]);
            }
            rhs[row] -= y;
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
            &mut vec![0.0; plan.unknowns.len()],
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
        inflow: &mut [f64],
    ) {
        // Sum nodal flows separately from head-loss corrections. Cancelling
        // them per link loses precision on nearly isolated components.
        if self.symbolic_llt.precise() {
            inflow.fill(0.);
            self.link_contributions::<true>(
                network,
                state,
                plan,
                values,
                rhs,
                link_coefficients,
                excess_flows,
                inflow,
            );
        } else {
            self.link_contributions::<false>(
                network,
                state,
                plan,
                values,
                rhs,
                link_coefficients,
                excess_flows,
                inflow,
            );
        }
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
        if self.symbolic_llt.precise() {
            for ((entry, &i), &q) in rhs.iter_mut().zip(&plan.unknowns).zip(inflow.iter()) {
                *entry += q - demands[i];
            }
        } else {
            for (entry, &i) in rhs.iter_mut().zip(&plan.unknowns) {
                *entry -= demands[i];
            }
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
    fn link_contributions<const PRECISE: bool>(
        &self,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        values: &mut [f64],
        rhs: &mut [f64],
        link_coefficients: &mut ResistanceCoefficients,
        excess_flows: &[f64],
        inflow: &mut [f64],
    ) {
        // viscosity is a global option, compute it once per assembly
        let viscosity = network.options.kinematic_viscosity();

        crate::model::pipe::PipeLoss::batch::<1, PRECISE>(
            &plan.batched_pipes,
            &state.resistances,
            &state.statuses,
            |i, _| state.flows[i],
            |i, _, coeff| (link_coefficients.g_inv[i], link_coefficients.y[i]) = coeff,
        );
        for &(i, loss) in &plan.other_losses {
            (link_coefficients.g_inv[i], link_coefficients.y[i]) = loss.coefficients(
                state.flows[i],
                state.resistances[i],
                state.settings[i],
                state.statuses[i],
            );
        }
        // Preserve the original accumulation order, including parallel pipes.
        for (i, prepared) in plan.interior.iter().enumerate() {
            if let Some(p) = prepared {
                let q = state.flows[i];
                let g_inv = link_coefficients.g_inv[i];
                let y = link_coefficients.y[i];
                values[p.diag_u as usize] += g_inv;
                if PRECISE {
                    inflow[p.u as usize] -= q;
                    inflow[p.v as usize] += q;
                }
                let y = if PRECISE { y } else { y - q };
                rhs[p.u as usize] += y;
                values[p.diag_v as usize] += g_inv;
                rhs[p.v as usize] -= y;
                values[p.off_diag as usize] -= g_inv;
                continue;
            }

            let link = &network.links[i];
            if plan.endpoints[i].disabled {
                continue;
            }

            let q = state.flows[i];
            let csc_index = &self.csc_indices[i];
            let inputs = CoefficientInputs {
                q,
                resistance: state.resistances[i],
                setting: state.settings[i],
                status: state.statuses[i],
                excess_flow_upstream: excess_flows[link.start_node],
                excess_flow_downstream: excess_flows[link.end_node],
                elevation_upstream: network.nodes[link.start_node].elevation,
                elevation_downstream: network.nodes[link.end_node].elevation,
                viscosity,
            };
            let mut coefficients = match &link.link_type {
                LinkType::Pump(pump) => pump.network_coefficients(&inputs, network),
                _ => link.coefficients(&inputs),
            };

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

            if PRECISE {
                if let Some(row) = u {
                    inflow[row] -= q;
                }
                if let Some(row) = v {
                    inflow[row] += q;
                }
            }
            plan.endpoints[i].add_rhs(
                rhs,
                &self.node_to_unknown,
                &state.heads,
                if PRECISE {
                    coefficients.y
                } else {
                    coefficients.y - q
                },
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
