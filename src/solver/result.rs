//! Container for per-report-step solver results (flows, heads, demands) in user units.

use crate::model::options::SimulationOptions;
use crate::model::units::{Cfs, FlowUnits, Ft, UnitSystem};
use crate::solver::state::SolverState;
use serde::Serialize;

#[derive(Serialize, Debug)]
pub struct SolverResult {
    pub flows: Vec<Vec<Cfs>>,
    pub heads: Vec<Vec<Ft>>,
    pub demands: Vec<Vec<Cfs>>,
}

impl SolverResult {
    pub fn new(n_links: usize, n_nodes: usize, n_steps: usize) -> Self {
        Self {
            flows: (0..n_steps).map(|_| vec![0.0; n_links]).collect(),
            heads: (0..n_steps).map(|_| vec![0.0; n_nodes]).collect(),
            demands: (0..n_steps).map(|_| vec![0.0; n_nodes]).collect(),
        }
    }

    // Closed links retain a small conductance during Newton iterations. Its
    // numerical flow must never appear in a hydraulic report.
    fn report_flows(state: &SolverState, flows: &mut [Cfs], scale: f64) {
        for ((dst, &q), &status) in flows.iter_mut().zip(&state.flows).zip(&state.statuses) {
            *dst = if status.is_closed() { 0.0 } else { q * scale };
        }
    }

    pub fn append(&mut self, state: &SolverState, step: usize) {
        Self::report_flows(state, &mut self.flows[step], 1.0);
        self.heads[step].clone_from(&state.heads);
        self.demands[step].clone_from(&state.demands);
    }

    /// Copy and convert one report in a single pass while its state is hot.
    pub(crate) fn write_report(
        state: &SolverState,
        options: &SimulationOptions,
        flows: &mut [Cfs],
        heads: &mut [Ft],
        demands: &mut [Cfs],
    ) {
        fn scale(to: &mut [f64], from: &[f64], factor: f64) {
            for (dst, src) in to.iter_mut().zip(from) {
                *dst = src * factor;
            }
        }
        let flow_scale = options.flow_units.per_cfs();
        Self::report_flows(state, flows, flow_scale);
        scale(heads, &state.heads, options.unit_system.per_feet());
        scale(demands, &state.demands, flow_scale);
    }

    // convert the solver units back to the original units
    pub fn convert_units(&mut self, to_flow_units: &FlowUnits, to_unit_system: &UnitSystem) {
        let flow_scale = to_flow_units.per_cfs();
        let head_scale = to_unit_system.per_feet();

        self.flows
            .iter_mut()
            .flatten()
            .for_each(|flow| *flow *= flow_scale);
        self.heads
            .iter_mut()
            .flatten()
            .for_each(|head| *head *= head_scale);
        self.demands
            .iter_mut()
            .flatten()
            .for_each(|demand| *demand *= flow_scale);
    }
}
