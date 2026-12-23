//! Ordered extended-period solves for reduced networks. Each block owns
//! whole paths and their attached trees. Only the retained junctions and
//! reservoirs cross block boundaries.
use super::{LinkStatus, Network, PassiveLink, Reduction, Segment, SolvePlan, SolverState};
use crate::model::options::SimulationOptions;
use crate::model::pipe::FixedPipes;
use crate::solver::hydraulicsolver::{Damping, IterationStatistics};
use crate::solver::lanes::Lanes;
use crate::solver::result::SolverResult;
use crate::solver::state::PatternPlan;
use rayon::prelude::*;

// Keep whole paths together so a worker can recover all interior heads
// without writing to another block. Branches are appended afterwards.
const SEGMENTS_PER_BLOCK: usize = 512;

struct LocalPath {
    start: usize,
    end: usize,
    last: usize,
    conductance: f64,
    offset: f64,
    demand: f64,
}

enum Parent {
    Local(usize),
    Core(usize),
}

#[derive(Default)]
struct Block {
    paths: Vec<LocalPath>,
    edges: Vec<Segment>,
    parents: Vec<Parent>,
    flows: Vec<f64>,
    heads: Vec<f64>,
    g: Vec<f64>,
    y: Vec<f64>,
    prefix: Vec<[f64; 2]>,
    pipes: FixedPipes,
    linear: Vec<usize>,
    other: Vec<(usize, PassiveLink, usize)>,
    stats: IterationStatistics,
}

impl Block {
    fn prepare(&mut self, network: &Network, state: &SolverState) -> Option<()> {
        let n = self.edges.len();
        self.g.resize(n, 0.);
        self.y.resize(n, 0.);
        self.heads.resize(n, 0.);
        self.prefix.resize(n - self.parents.len(), [0.; 2]);
        let visc = network.options.kinematic_viscosity();
        let mut pipes = Vec::with_capacity(n);
        for (k, e) in self.edges.iter().enumerate() {
            let i = e.link;
            self.flows.push(state.flows[i]);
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
                self.g[k] = gradient.recip();
                self.linear.push(k);
            } else {
                self.other.push((k, loss, i));
            }
        }
        self.pipes = FixedPipes::new(pipes.into_iter());
        Some(())
    }

    fn linearize(&mut self, withdrawals: &[f64], state: &SolverState) -> bool {
        let f = &self.flows;
        let g = &mut self.g;
        let y = &mut self.y;
        self.pipes.eval(f, g, y);
        for &i in &self.linear {
            y[i] = f[i];
        }
        for &(i, loss, link) in &self.other {
            (g[i], y[i]) = loss.coefficients(
                f[i],
                state.resistances[link],
                state.settings[link],
                state.statuses[link],
            );
        }
        if !g.iter().fold(true, |ok, &x| ok & x.valid_conductance()) {
            return false;
        }
        // For each path, keep the same linearized head drop Q*r - s
        // and demand prefix as the general reduced solve.
        let mut start = 0;
        let n = self.prefix.len();
        let edges = &self.edges[..n];
        let f = &f[..n];
        let y = &y[..n];
        let g = &g[..n];
        for path in &mut self.paths {
            assert!(path.last < n);
            let (mut r, mut s, mut d) = (0., 0., 0.);
            for k in start..path.last {
                let step = &edges[k];
                let res = g[k].recip();
                r += res;
                s += (d + step.sign * (f[k] - y[k])) * res;
                self.prefix[k] = [r, s];
                d += withdrawals[step.end];
            }
            let k = path.last;
            // The final endpoint is retained. Its demand belongs to the core.
            let res = g[k].recip();
            r += res;
            s += (d + edges[k].sign * (f[k] - y[k])) * res;
            self.prefix[k] = [r, s];
            path.demand = d;
            path.conductance = r.recip();
            path.offset = s * path.conductance;
            start = k + 1;
        }
        true
    }

    #[inline]
    fn update_flow(
        q: &mut f64,
        g: f64,
        y: f64,
        dh: f64,
        omega: f64,
        stats: &mut IterationStatistics,
    ) {
        let dq = omega * (y - g * dh);
        *q -= dq;
        stats.max_dq = stats.max_dq.max(dq.abs());
        stats.sum_dq += dq.abs();
        stats.sum_q += q.abs();
    }

    // Recover each head and immediately update its incoming link. The
    // stored sign maps the path orientation back to the original link.
    fn update(&mut self, withdrawals: &[f64], heads: &[f64], omega: f64) {
        let mut stats = IterationStatistics::default();
        let n = self.prefix.len();
        let edges = &self.edges[..n];
        let f = &mut self.flows[..n];
        let y = &self.y[..n];
        let g = &self.g[..n];
        let h = &mut self.heads[..n];
        let mut first = 0;
        for path in &self.paths {
            let start = heads[path.start];
            let end = heads[path.end];
            let q = (start - end + self.prefix[path.last][1]) * path.conductance;
            let mut prev = start;
            for k in first..path.last {
                let [r, s] = self.prefix[k];
                let v = start + (s - q * r);
                h[k] = v;
                Self::update_flow(
                    &mut f[k],
                    g[k],
                    y[k],
                    (prev - v) * edges[k].sign,
                    omega,
                    &mut stats,
                );
                prev = v;
            }
            h[path.last] = end;
            let k = path.last;
            Self::update_flow(
                &mut f[k],
                g[k],
                y[k],
                (prev - end) * edges[k].sign,
                omega,
                &mut stats,
            );
            first = path.last + 1;
        }
        for (j, parent) in self.parents.iter().enumerate() {
            let k = first + j;
            let p = match *parent {
                Parent::Local(t) => self.heads[t],
                Parent::Core(t) => heads[t],
            };
            let e = &self.edges[k];
            let q = self.flows[k];
            let h = p - (withdrawals[e.end] - e.sign * (q - self.y[k])) * self.g[k].recip();
            self.heads[k] = h;
            Self::update_flow(
                &mut self.flows[k],
                self.g[k],
                self.y[k],
                (p - h) * e.sign,
                omega,
                &mut stats,
            );
        }
        self.stats = stats;
    }
}

struct PathBlocks {
    blocks: Vec<Block>,
    // Location of each path in the original matrix assembly order.
    order: Vec<(usize, usize)>,
}

impl Reduction {
    fn blocks(&self, network: &Network, state: &SolverState) -> Option<PathBlocks> {
        let mut blocks = Vec::new();
        let mut owner = vec![None; state.heads.len()];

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
            for k in begin..=path.last {
                let e = &self.segments[k];
                if k != path.last {
                    owner[e.end] = Some((idx, b.edges.len()));
                }
                b.edges.push(*e);
            }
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
        if blocks.is_empty() {
            return None;
        }
        // Walk from roots to leaves. A branch attached to a path interior
        // or to another branch must follow its parent in the same block.
        // Branches rooted at a retained node can read its global head.
        for (j, e) in self.branches.iter().rev().enumerate() {
            let (idx, parent) = match owner[e.parent] {
                Some((idx, t)) => (idx, Parent::Local(t)),
                None => (j % blocks.len(), Parent::Core(e.parent)),
            };
            let b = &mut blocks[idx];
            owner[e.child] = Some((idx, b.edges.len()));
            b.parents.push(parent);
            b.edges.push(Segment {
                link: e.link,
                end: e.child,
                sign: e.sign,
            });
        }
        for b in &mut blocks {
            b.prepare(network, state)?;
        }
        Some(PathBlocks { blocks, order })
    }

    fn ordered_step(
        &self,
        w: &mut super::Workspace<f64>,
        groups: &mut PathBlocks,
        state: &SolverState,
        heads: &mut [f64],
        options: &SimulationOptions,
        multi: bool,
    ) -> Option<()> {
        let PathBlocks { blocks, order } = groups;
        let mut damping = Damping::new();

        for _ in 0..options.max_trials {
            let good = if multi {
                blocks
                    .par_iter_mut()
                    .all(|b| b.linearize(&w.withdrawals, state))
            } else {
                blocks
                    .iter_mut()
                    .all(|b| b.linearize(&w.withdrawals, state))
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
                    .for_each(|b| b.update(&w.withdrawals, heads, damping.factor));
            } else {
                for b in blocks.iter_mut() {
                    b.update(&w.withdrawals, heads, damping.factor);
                }
            }
            // Combine block sums in a fixed order, independent of scheduling.
            let mut stats = IterationStatistics::default();
            for b in blocks.iter() {
                stats.sum_q += b.stats.sum_q;
                stats.sum_dq += b.stats.sum_dq;
                stats.max_dq = stats.max_dq.max(b.stats.max_dq);
            }
            let rel = stats.relative_change(options);
            damping.update(rel, options);
            if stats.converged(rel, options) {
                return Some(());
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
        let mut groups = r.blocks(network, state)?;
        let workers = if workers > 1 {
            let available = std::thread::available_parallelism().map_or(1, |n| n.get());
            workers.min(groups.blocks.len()).min(available)
        } else {
            1
        };
        let multi = workers > 1;
        let mut run = || {
            let mut buf = None;
            let mut heads = state.heads.clone();
            let options = &network.options;
            let qs = options.flow_units.per_cfs();
            let hs = options.unit_system.per_feet();

            for step in 0..results.heads.len() {
                let demands = &mut results.demands[step];
                patterns.apply_to(
                    &mut heads,
                    demands,
                    network,
                    step * options.time_options.report_timestep,
                );
                let w = r.prepare(&mut buf, heads.len(), |i| demands[i]);
                r.ordered_step(w, &mut groups, state, &mut heads, options, multi)?;
                let last = step + 1 == results.heads.len();
                let f = &mut results.flows[step];
                let h = &mut results.heads[step];
                for (dest, &x) in h.iter_mut().zip(&heads) {
                    *dest = x * hs;
                }
                for b in &groups.blocks {
                    for ((e, &q), &v) in b.edges.iter().zip(&b.flows).zip(&b.heads) {
                        f[e.link] = q * qs;
                        h[e.end] = v * hs;
                    }
                }
                if last {
                    state.demands.copy_from_slice(demands);
                    state.heads.copy_from_slice(&heads);
                    for b in &groups.blocks {
                        for ((e, &q), &v) in b.edges.iter().zip(&b.flows).zip(&b.heads) {
                            state.flows[e.link] = q;
                            state.heads[e.end] = v;
                        }
                    }
                }
                for d in demands {
                    *d *= qs;
                }
            }
            Some(())
        };
        if multi {
            // Build one pool for the entire series. A failed pool creation
            // leaves the caller free to use the ordinary sequential solver.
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
