//! Time-ordered solves for reduced demand-driven networks. Continuity fixes
//! all flows in a dead-end tree, and leaves one unknown flow per path.
//! Only the retained junction heads enter the sparse solve.
use super::{
    Branch, LinkStatus, Network, PassiveLink, Reduction, Segment, SolvePlan, SolverState, Workspace,
};
use crate::model::options::SimulationOptions;
use crate::model::pipe::FixedPipes;
use crate::solver::hydraulicsolver::{Damping, IterationStatistics};
use crate::solver::result::SolverResult;
use crate::solver::state::PatternPlan;
use rayon::prelude::*;

const SEGMENTS_PER_BLOCK: usize = 512;

struct LocalPath {
    start: usize,
    end: usize,
    last: usize,
    conductance: f64,
    offset: f64,
    demand: f64,
}

#[derive(Default)]
struct Coefficients {
    // Drop in the original link direction is gradient * Q_new - offset.
    gradient: Vec<f64>,
    offset: Vec<f64>,
    pipes: FixedPipes,
    other: Vec<(usize, PassiveLink, usize)>,
}

impl Coefficients {
    fn new(
        network: &Network,
        state: &SolverState,
        links: impl ExactSizeIterator<Item = usize>,
    ) -> Option<Self> {
        let n = links.len();
        let mut batch = Self {
            gradient: vec![0.; n],
            offset: vec![0.; n],
            ..Self::default()
        };
        let visc = network.options.kinematic_viscosity();
        let mut pipes = Vec::with_capacity(n);
        for (k, i) in links.enumerate() {
            let loss = PassiveLink::new(&network.links[i], visc)?;
            if let PassiveLink::Pipe(pipe) = loss
                && pipe.supports_batch()
                && !matches!(
                    state.statuses[i],
                    LinkStatus::Closed | LinkStatus::TempClosed
                )
            {
                pipes.push((k, pipe, state.resistances[i]));
            } else if let PassiveLink::Throttle(p) = loss
                && let Some(gradient) = p.constant_gradient(state.statuses[i], state.settings[i])
            {
                batch.gradient[k] = gradient;
            } else {
                batch.other.push((k, loss, i));
            }
        }
        batch.pipes = FixedPipes::new(pipes.into_iter());
        Some(batch)
    }

    fn evaluate(&mut self, state: &SolverState, flows: &[f64]) -> bool {
        self.pipes
            .linearize(flows, &mut self.gradient, &mut self.offset);
        for &(i, loss, link) in &self.other {
            let (inv, correction) = loss.coefficients(
                flows[i],
                state.resistances[link],
                state.settings[link],
                state.statuses[link],
            );
            self.gradient[i] = inv.recip();
            self.offset[i] = (flows[i] - correction) * self.gradient[i];
        }
        self.gradient.iter().fold(true, |ok, &x| {
            ok & (x >= f64::MIN_POSITIVE) & (x <= f64::MIN_POSITIVE.recip())
        })
    }
}

#[derive(Default)]
struct Block {
    paths: Vec<LocalPath>,
    edges: Vec<Segment>,
    flows: Vec<f64>,
    // Withdrawal upstream of each segment in path order.
    withdrawn: Vec<f64>,
    coefficients: Coefficients,
    prefix: Vec<[f64; 2]>,
    stats: IterationStatistics,
}

impl Block {
    // All iterations in a timestep share the same withdrawal profile.
    fn set_demands(&mut self, withdrawals: &[f64]) {
        let mut first = 0;
        for path in &mut self.paths {
            let mut demand = 0.;
            for k in first..path.last {
                self.withdrawn[k] = demand;
                demand += withdrawals[self.edges[k].end];
            }
            self.withdrawn[path.last] = demand;
            path.demand = demand;
            first = path.last + 1;
        }
    }

    fn linearize(&mut self, state: &SolverState) -> bool {
        if !self.coefficients.evaluate(state, &self.flows) {
            return false;
        }
        let n = self.prefix.len();
        let edges = &self.edges[..n];
        let offset = &self.coefficients.offset[..n];
        let gradient = &self.coefficients.gradient[..n];
        let d = &self.withdrawn[..n];
        let mut first = 0;
        for path in &mut self.paths {
            assert!(path.last < n);
            // After segment k, the cumulative head drop is Q_in * r - s.
            let (mut r, mut s) = (0., 0.);
            for k in first..=path.last {
                let res = gradient[k];
                r += res;
                s += d[k] * res + edges[k].sign * offset[k];
                self.prefix[k] = [r, s];
            }
            path.conductance = r.recip();
            path.offset = s * path.conductance;
            first = path.last + 1;
        }
        true
    }

    // The undamped Newton solution satisfies continuity exactly. In the
    // path orientation each segment carries Q_in minus prior withdrawals.
    fn update(&mut self, heads: &[f64], omega: f64) {
        let mut stats = IterationStatistics::default();
        let n = self.prefix.len();
        let f = &mut self.flows[..n];
        let edges = &self.edges[..n];
        let d = &self.withdrawn[..n];
        let mut first = 0;
        for path in &self.paths {
            let q = (heads[path.start] - heads[path.end] + self.prefix[path.last][1])
                * path.conductance;
            for k in first..=path.last {
                let target = edges[k].sign * (q - d[k]);
                let dq = omega * (f[k] - target);
                f[k] = if omega == 1.0 { target } else { f[k] - dq };
                stats.max_dq = stats.max_dq.max(dq.abs());
                stats.sum_q += f[k].abs();
                stats.sum_dq += dq.abs();
            }
            first = path.last + 1;
        }
        self.stats = stats;
    }

    // Only the final linearization needs interior heads. Use the undamped
    // head solution even when the flow update was under-relaxed.
    fn recover(&self, heads: &mut [f64], flows: &mut [f64]) {
        let mut first = 0;
        for path in &self.paths {
            let start = heads[path.start];
            let q = (start - heads[path.end] + self.prefix[path.last][1]) * path.conductance;
            for k in first..path.last {
                flows[self.edges[k].link] = self.flows[k];
                let [r, s] = self.prefix[k];
                heads[self.edges[k].end] = start + (s - q * r);
            }
            flows[self.edges[path.last].link] = self.flows[path.last];
            first = path.last + 1;
        }
    }
}

struct Trees<'a> {
    branches: &'a [Branch],
    coefficients: Coefficients,
    previous: Vec<f64>,
    target: Vec<f64>,
}

impl<'a> Trees<'a> {
    fn new(branches: &'a [Branch], network: &Network, state: &SolverState) -> Option<Self> {
        let links = branches.iter().rev().map(|b| b.link);
        Some(Self {
            branches,
            coefficients: Coefficients::new(network, state, links.clone())?,
            previous: links.map(|i| state.flows[i]).collect(),
            target: vec![0.; branches.len()],
        })
    }

    // The first iteration is always undamped. Branch flows reach the
    // subtree demand in that iteration and stay there for this report.
    fn set_demands(&mut self, withdrawals: &[f64]) -> IterationStatistics {
        let mut stats = IterationStatistics::default();
        for ((b, q), &before) in self
            .branches
            .iter()
            .rev()
            .zip(&mut self.target)
            .zip(&self.previous)
        {
            *q = withdrawals[b.child] * b.sign;
            let dq = (*q - before).abs();
            stats.sum_dq += dq;
            stats.max_dq = stats.max_dq.max(dq);
            stats.sum_q += q.abs();
        }
        stats
    }

    fn recover(
        &mut self,
        state: &SolverState,
        heads: &mut [f64],
        flows: &mut [f64],
        iterations: usize,
    ) -> Option<()> {
        // Match the operating point at the start of the final iteration.
        let initial = if iterations == 1 {
            &self.previous
        } else {
            &self.target
        };
        let c = &mut self.coefficients;
        if !c.evaluate(state, initial) {
            return None;
        }
        for (i, b) in self.branches.iter().rev().enumerate() {
            let q = self.target[i];
            heads[b.child] = heads[b.parent] - b.sign * (q * c.gradient[i] - c.offset[i]);
            flows[b.link] = q;
        }
        std::mem::swap(&mut self.previous, &mut self.target);
        Some(())
    }
}

struct PathBlocks {
    blocks: Vec<Block>,
    order: Vec<(usize, usize)>,
    workers: usize,
}

impl Reduction {
    fn blocks(&self, network: &Network, state: &SolverState, workers: usize) -> Option<PathBlocks> {
        if self.paths.is_empty() {
            return None;
        }
        let mut blocks = Vec::new();
        let mut begin = 0;
        let mut order = vec![(0, 0); self.paths.len()];
        // Give the inner loops predictable trip counts, while retaining
        // the link order along each path and the original matrix sum order.
        let mut list = Vec::with_capacity(self.paths.len());
        for (i, p) in self.paths.iter().enumerate() {
            list.push((p.last + 1 - begin, begin, i));
            begin = p.last + 1;
        }
        list.sort_unstable_by_key(|x| x.0);
        for (_, begin, i) in list {
            let path = &self.paths[i];
            if blocks
                .last()
                .is_none_or(|b: &Block| b.edges.len() >= SEGMENTS_PER_BLOCK)
            {
                blocks.push(Block::default());
            }
            let idx = blocks.len() - 1;
            let b = &mut blocks[idx];
            b.edges.extend_from_slice(&self.segments[begin..=path.last]);
            order[i] = (idx, b.paths.len());
            b.paths.push(LocalPath {
                start: path.start,
                end: path.end,
                last: b.edges.len() - 1,
                conductance: 0.,
                offset: 0.,
                demand: 0.,
            });
        }
        for b in &mut blocks {
            let links = b.edges.iter().map(|e| e.link);
            b.coefficients = Coefficients::new(network, state, links.clone())?;
            b.flows = links.map(|i| state.flows[i]).collect();
            b.withdrawn.resize(b.edges.len(), 0.);
            b.prefix.resize(b.edges.len(), [0.; 2]);
        }
        let workers = if workers > 1 {
            let available = std::thread::available_parallelism().map_or(1, |n| n.get());
            workers.min(blocks.len()).min(available)
        } else {
            1
        };
        Some(PathBlocks {
            blocks,
            order,
            workers,
        })
    }

    fn ordered_step(
        &self,
        w: &mut Workspace<f64>,
        groups: &mut PathBlocks,
        state: &SolverState,
        heads: &mut [f64],
        options: &SimulationOptions,
        branches: IterationStatistics,
    ) -> Option<usize> {
        let PathBlocks {
            blocks,
            order,
            workers,
        } = groups;
        let multi = *workers > 1;
        let mut damping = Damping::new();
        for b in blocks.iter_mut() {
            b.set_demands(&w.withdrawals);
        }
        for iteration in 1..=options.max_trials {
            let good = if multi {
                blocks.par_iter_mut().all(|b| b.linearize(state))
            } else {
                blocks.iter_mut().all(|b| b.linearize(state))
            };
            if !good {
                return None;
            }
            self.clear_matrix(w);
            for (path, &(block, index)) in self.paths.iter().zip(order.iter()) {
                let local = &blocks[block].paths[index];
                path.accumulate(w, heads, local.conductance, local.offset, local.demand);
            }
            if !self.solve_core(w, heads) {
                return None;
            }
            if multi {
                blocks
                    .par_iter_mut()
                    .for_each(|b| b.update(heads, damping.factor));
            } else {
                for b in blocks.iter_mut() {
                    b.update(heads, damping.factor);
                }
            }
            // Fixed reduction order keeps results independent of scheduling.
            let mut stats = IterationStatistics::default();
            for b in blocks.iter() {
                stats.sum_q += b.stats.sum_q;
                stats.sum_dq += b.stats.sum_dq;
                stats.max_dq = stats.max_dq.max(b.stats.max_dq);
            }
            stats.sum_q += branches.sum_q;
            if iteration == 1 {
                stats.sum_dq += branches.sum_dq;
                stats.max_dq = stats.max_dq.max(branches.max_dq);
            }
            let rel = stats.relative_change(options);
            damping.update(rel, options);
            if stats.converged(rel, options) {
                return Some(iteration);
            }
        }
        None
    }
}

impl SolvePlan {
    // Keep the caller's state untouched until every step has converged.
    // On failure the existing solver retries with its usual pivot recovery.
    pub(crate) fn ordered(
        &self,
        network: &Network,
        state: &mut SolverState,
        patterns: &PatternPlan,
        results: &mut SolverResult,
        workers: usize,
    ) -> Option<()> {
        let r = self.reduction.as_ref()?;
        let mut groups = r.blocks(network, state, workers)?;
        let workers = groups.workers;
        let mut run = || {
            let mut buf = None;
            let mut heads = state.heads.clone();
            let mut flows = state.flows.clone();
            let mut trees = Trees::new(&r.branches, network, state)?;
            let mut demands = vec![0.; heads.len()];
            let options = &network.options;
            let qs = options.flow_units.per_cfs();
            let hs = options.unit_system.per_feet();

            for step in 0..results.heads.len() {
                patterns.apply_to(
                    &mut heads,
                    &mut demands,
                    network,
                    step * options.time_options.report_timestep,
                );
                let w = r.prepare(&mut buf, heads.len(), |i| demands[i]);
                let branches = trees.set_demands(&w.withdrawals);
                let iterations =
                    r.ordered_step(w, &mut groups, state, &mut heads, options, branches)?;
                for b in &groups.blocks {
                    b.recover(&mut heads, &mut flows);
                }
                trees.recover(state, &mut heads, &mut flows, iterations)?;
                for (out, &x) in results.flows[step].iter_mut().zip(&flows) {
                    *out = x * qs;
                }
                for (out, &x) in results.heads[step].iter_mut().zip(&heads) {
                    *out = x * hs;
                }
                for (out, &x) in results.demands[step].iter_mut().zip(&demands) {
                    *out = x * qs;
                }
            }
            state.flows = flows;
            state.heads = heads;
            state.demands = demands;
            Some(())
        };
        if workers > 1 {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .ok()?
                .install(run)
        } else {
            run()
        }
    }
}
