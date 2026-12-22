//! Solve two independent passive-network reports along one sparse traversal.
use super::hydraulicsolver::{Damping, HydraulicSolver, IterationStatistics, SharedStart};
use super::lanes::Pair;
use super::linear::LinearScratch;
use super::plan::SolvePlan;
use super::result::SolverResult;
use super::state::{PatternPlan, SolverState};
use crate::model::link::{LinkStatus, PassiveLink};
use crate::model::network::Network;
use rayon::prelude::*;

struct PairScratch {
    reduced: Option<super::reduction::Workspace<Pair>>,
    flows: Vec<Pair>,
    heads: Vec<Pair>,
    values: Vec<Pair>,
    rhs: Vec<Pair>,
    g_inv: Vec<Pair>,
    y: Vec<Pair>,
    linear: LinearScratch<Pair>,
}

impl PairScratch {
    fn new(solver: &HydraulicSolver) -> Self {
        let n = solver.csc_indices.len();
        Self {
            reduced: None,
            flows: vec![Pair::default(); n],
            heads: vec![Pair::default(); solver.node_to_unknown.len()],
            values: vec![Pair::default(); solver.sparsity_pattern.compute_nnz()],
            rhs: vec![Pair::default(); solver.sparsity_pattern.nrows()],
            g_inv: vec![Pair::default(); n],
            y: vec![Pair::default(); n],
            linear: solver.symbolic_llt.scratch(),
        }
    }
}

/// SharedStart is only produced for demand-driven networks with passive
/// links, no active emitters and a nonsingular simplicial factorization.
pub(crate) struct PairedReports<'a> {
    pub solver: &'a HydraulicSolver,
    pub network: &'a Network,
    pub plan: &'a SolvePlan,
    pub patterns: &'a PatternPlan,
    pub initial: &'a SolverState,
    pub start: &'a SharedStart,
}

impl PairedReports<'_> {
    /// Return the number of completed reports after time zero. If any
    /// pair needs pivot recovery or exceeds the iteration limit, retry
    /// through the general solver to preserve its error handling and order.
    pub(crate) fn solve_prefix(&self, results: &mut SolverResult, cycle: usize) -> usize {
        let pairs = cycle / 2;
        // Preserve parallelism when the pool has more workers than pairs.
        // Verbose logging needs the per-link diagnostics of solve_step.
        if pairs < rayon::current_num_threads()
            || log::log_enabled!(log::Level::Debug)
            || self.plan.endpoints.iter().any(|e| e.disabled)
            || self.initial.statuses.contains(&LinkStatus::TempClosed)
            || self.initial.emitter_flows.iter().any(|&q| q != 0.0)
        {
            return 0;
        }
        let count = 2 * pairs;
        let success = results.flows[1..=count]
            .par_chunks_mut(2)
            .zip(results.heads[1..=count].par_chunks_mut(2))
            .zip(results.demands[1..=count].par_chunks_mut(2))
            .enumerate()
            .map_init(
                || PairScratch::new(self.solver),
                |s, (i, ((f, h), d))| self.solve(s, 1 + 2 * i, f, h, d),
            )
            .all(|ok| ok);
        if success { count } else { 0 }
    }

    fn solve(
        &self,
        scratch: &mut PairScratch,
        first: usize,
        flows: &mut [Vec<f64>],
        heads: &mut [Vec<f64>],
        demands: &mut [Vec<f64>],
    ) -> bool {
        let options = &self.network.options;
        let mut done = [false; 2];
        let mut damping = [Damping::new(), Damping::new()];
        for lane in 0..2 {
            heads[lane].copy_from_slice(&self.initial.heads);
            self.patterns.apply_to(
                &mut heads[lane],
                &mut demands[lane],
                self.network,
                (first + lane) * options.time_options.report_timestep,
            );
        }
        for (i, h) in scratch.heads.iter_mut().enumerate() {
            *h = Pair([heads[0][i], heads[1][i]]);
        }
        for (q, &initial) in scratch.flows.iter_mut().zip(&self.initial.flows) {
            *q = Pair::from(initial);
        }

        if let Some(r) = &self.plan.reduction {
            r.prepare(&mut scratch.reduced, scratch.heads.len(), |i| {
                Pair([demands[0][i], demands[1][i]])
            });
        }
        for iteration in 1..=options.max_trials {
            let first_iteration = iteration == 1;
            // Keep the shared first factorization. The reduced matrix applies
            // once the two reports need independent Jacobians.
            if !first_iteration
                && let (Some(r), Some(w)) = (&self.plan.reduction, &mut scratch.reduced)
            {
                r.coefficients::<Pair, 2>(
                    self.plan,
                    self.initial,
                    &scratch.flows,
                    &mut scratch.g_inv,
                    &mut scratch.y,
                );
                if !r.solve(
                    w,
                    &mut scratch.heads,
                    &scratch.flows,
                    &scratch.g_inv,
                    &scratch.y,
                ) {
                    return false;
                }
            } else if !self.solve_full(scratch, demands, first_iteration) {
                return false;
            }
            let omega = Pair([damping[0].factor, damping[1].factor]);
            let stats = if first_iteration {
                self.update::<true>(scratch, omega)
            } else {
                self.update::<false>(scratch, omega)
            };
            for lane in 0..2 {
                if done[lane] {
                    continue;
                }
                let rel = stats[lane].relative_change(options);
                damping[lane].update(rel, options);
                // Save each lane as soon as it converges. Further iterations
                // for its neighbour must never overwrite that report.
                if stats[lane].converged(rel, options) {
                    let f = options.flow_units.per_cfs();
                    let h = options.unit_system.per_feet();
                    for (dst, q) in flows[lane].iter_mut().zip(&scratch.flows) {
                        *dst = q.0[lane] * f;
                    }
                    for (dst, head) in heads[lane].iter_mut().zip(&scratch.heads) {
                        *dst = head.0[lane] * h;
                    }
                    done[lane] = true;
                }
            }
            if done[0] && done[1] {
                let scale = options.flow_units.per_cfs();
                for row in demands {
                    for d in row {
                        *d *= scale;
                    }
                }
                return true;
            }
        }
        false
    }

    fn solve_full(
        &self,
        scratch: &mut PairScratch,
        demands: &[Vec<f64>],
        first_iteration: bool,
    ) -> bool {
        scratch.rhs.fill(Pair::default());
        if first_iteration {
            for (i, link) in self.plan.endpoints.iter().enumerate() {
                let g = Pair::from(self.start.coefficients.g_inv[i]);
                let y = Pair::from(self.start.coefficients.y[i]);
                link.add_rhs(
                    &mut scratch.rhs,
                    &self.solver.node_to_unknown,
                    &scratch.heads,
                    scratch.flows[i] - y,
                    g,
                );
            }
        } else {
            self.assemble(scratch);
        }
        for (row, &i) in scratch.rhs.iter_mut().zip(&self.plan.unknowns) {
            *row -= Pair([demands[0][i], demands[1][i]]);
        }
        if first_iteration {
            self.solver.symbolic_llt.solve_factored(
                &self.start.factor,
                &mut scratch.rhs,
                &mut scratch.linear,
            );
        } else if self
            .solver
            .symbolic_llt
            .solve_simplicial(&scratch.values, &mut scratch.rhs, &mut scratch.linear)
            .is_err()
        {
            return false;
        }
        for (&node, &h) in self.plan.unknowns.iter().zip(&scratch.rhs) {
            scratch.heads[node] = h;
        }
        true
    }

    fn assemble(&self, s: &mut PairScratch) {
        s.values.fill(Pair::default());
        let viscosity = self.network.options.kinematic_viscosity();
        crate::model::pipe::PipeLoss::batch::<2>(
            &self.plan.batched_pipes,
            &self.initial.resistances,
            &self.initial.statuses,
            |i, lane| s.flows[i].0[lane],
            |i, lane, coeff| (s.g_inv[i].0[lane], s.y[i].0[lane]) = coeff,
        );
        for (i, link) in self.plan.interior.iter().enumerate() {
            let loss = match link {
                Some(link) => link.loss,
                // Boundary links are excluded from the interior pipe batch.
                None => Some(
                    PassiveLink::new(&self.network.links[i], viscosity)
                        .expect("shared first Jacobian requires passive links"),
                ),
            };
            let q = s.flows[i];
            if let Some(loss) = loss {
                let [(g0, y0), (g1, y1)] = q.0.map(|q| {
                    loss.coefficients(
                        q,
                        self.initial.resistances[i],
                        self.initial.settings[i],
                        self.initial.statuses[i],
                    )
                });
                s.g_inv[i] = Pair([g0, g1]);
                s.y[i] = Pair([y0, y1]);
            }
            let g = s.g_inv[i];
            let y = s.y[i];
            if let Some(p) = link {
                p.accumulate(&mut s.values, &mut s.rhs, q - y, g);
            } else {
                let col = &self.solver.csc_indices[i];
                self.plan.endpoints[i].add_rhs(
                    &mut s.rhs,
                    &self.solver.node_to_unknown,
                    &s.heads,
                    q - y,
                    g,
                );
                if let Some(u) = col.diag_u {
                    s.values[u] += g;
                }
                if let Some(v) = col.diag_v {
                    s.values[v] += g;
                }
                if let Some(p) = col.off_diag {
                    s.values[p] -= g;
                }
            }
        }
    }

    fn update<const FIRST: bool>(
        &self,
        s: &mut PairScratch,
        omega: Pair,
    ) -> [IterationStatistics; 2] {
        let mut dq_sum = Pair::default();
        let mut q_sum = Pair::default();
        let mut max = [0.0; 2];
        for (i, link) in self.plan.endpoints.iter().enumerate() {
            let dh = s.heads[link.start] - s.heads[link.end];
            let (g, y) = if FIRST {
                (
                    Pair::from(self.start.coefficients.g_inv[i]),
                    Pair::from(self.start.coefficients.y[i]),
                )
            } else {
                (s.g_inv[i], s.y[i])
            };
            let dq = omega * (y - g * dh);
            s.flows[i] -= dq;
            dq_sum += Pair(dq.0.map(f64::abs));
            q_sum += Pair(s.flows[i].0.map(f64::abs));
            for (m, d) in max.iter_mut().zip(dq.0) {
                if d.abs() > *m {
                    *m = d.abs();
                }
            }
        }
        std::array::from_fn(|i| IterationStatistics {
            sum_dq: dq_sum.0[i],
            sum_q: q_sum.0[i],
            max_dq: max[i],
            ..Default::default()
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::model::network::{Network, PatternData};
    use crate::simulation::Simulation;

    #[test]
    fn odd_cycle_matches_individual_reports_including_last_and_repeated_steps() {
        let mut network = Network::from_file("tests/viscosity.inp").unwrap();
        network
            .add_pattern(
                "1",
                &PatternData {
                    multipliers: vec![1.0, 0.02, 0.5, 1.0, 1.7],
                },
            )
            .unwrap();
        let times = &mut network.options.time_options;
        times.duration = 11 * times.report_timestep;
        times.pattern_timestep = times.report_timestep;

        // Five reports per cycle. One worker solves two pairs and one tail
        // report. Three workers use the individual-report path throughout.
        let solve = |workers| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            let mut sim = Simulation::new(network.clone());
            pool.install(|| sim.solve_hydraulics(true)).unwrap()
        };
        let paired = solve(1);
        let reference = solve(3);
        assert_ne!(paired.flows[4], paired.flows[5]);
        assert_eq!(paired.flows[5], paired.flows[10]);
        assert_eq!(paired.heads, reference.heads);
        assert_eq!(paired.demands, reference.demands);
        assert_eq!(paired.flows, reference.flows);
    }
}
