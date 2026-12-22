//! Condense demand-driven trees for one hydraulic iteration.
//! Only the linearized system is reduced. All physical links still use their
//! own head loss law, and the full-network Newton convergence test is unchanged.

use super::lanes::Lanes;
use super::linear::{LinearScratch, LinearSolver};
use super::matrix::{find_csc_index, lower_pattern};
use super::plan::SolvePlan;
use super::state::SolverState;
use crate::model::link::{LinkStatus, LinkType, PassiveLink};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::DemandModel;
use crate::model::pipe::PipeLoss;

// A branch is oriented from the parent toward the leaf. The sign converts
// from the original link orientation. Branches are stored leaves first.
struct Branch {
    child: usize,
    parent: usize,
    link: usize,
    sign: f64,
}

// Each retained link contributes to the smaller system in its original orientation.
struct Path {
    start: usize,
    end: usize,
    link: usize,
    // Each unknown endpoint has a row and a diagonal position in the
    // reduced matrix. Reservoirs contribute only to the right-hand side.
    u: Option<(usize, usize)>,
    v: Option<(usize, usize)>,
    off: Option<usize>,
}

pub(super) struct Reduction {
    branches: Vec<Branch>,
    paths: Vec<Path>,
    core: Vec<usize>,
    unbatched: Vec<(usize, PassiveLink)>,
    solver: Option<LinearSolver>,
    nnz: usize,
}

pub(super) struct Workspace<T> {
    linear: Option<LinearScratch<T>>,
    withdrawals: Vec<T>,
    values: Vec<T>,
    rhs: Vec<T>,
}

impl Reduction {
    pub(super) fn new(network: &Network, plan: &SolvePlan, state: &SolverState) -> Option<Self> {
        if network.options.demand_model != DemandModel::DDA
            || !network.controls.is_empty()
            || !network.rules.is_empty()
            || !plan.emitters.is_empty()
            || !plan.tanks.is_empty()
            || plan
                .endpoints
                .iter()
                .any(|e| !e.passive || e.disabled || e.start == e.end)
            || state.statuses.contains(&LinkStatus::TempClosed)
            || state.emitter_flows.iter().any(|&q| q != 0.0)
            || network.nodes.iter().any(|n| n.disabled)
        {
            return None;
        }
        let n = network.nodes.len();
        let mut keep: Vec<_> = network
            .nodes
            .iter()
            .map(|n| matches!(n.node_type, NodeType::Reservoir(_)))
            .collect();
        if !keep.contains(&true) {
            return None;
        }
        let mut degree = vec![0usize; n];
        // At degree one the XOR identifies the remaining link.
        let mut incident = vec![0usize; n];
        let mut unbatched = Vec::new();
        let viscosity = network.options.kinematic_viscosity();
        for (i, e) in plan.endpoints.iter().enumerate() {
            if matches!(network.links[i].link_type, LinkType::Pipe(ref p) if p.check_valve) {
                return None;
            }
            if !matches!(&plan.interior[i], Some(p) if p.loss.is_none()) {
                unbatched.push((i, PassiveLink::new(&network.links[i], viscosity)?));
            }
            for node in [e.start, e.end] {
                degree[node] += 1;
                incident[node] ^= i;
                // Keep both endpoints of the artificial high resistance.
                if matches!(
                    state.statuses[i],
                    LinkStatus::Closed | LinkStatus::FixedClosed
                ) {
                    keep[node] = true;
                }
            }
        }
        let mut used = vec![false; plan.endpoints.len()];
        // Follow each leaf inward until reaching an anchor or a fork. A fork
        // is revisited when its last dangling branch has been removed.
        let mut branches = Vec::new();
        for &node in &plan.unknowns {
            let mut child = node;
            while degree[child] == 1 && !keep[child] {
                let link = incident[child];
                let e = &plan.endpoints[link];
                let (parent, sign) = if e.end == child {
                    (e.start, 1.)
                } else {
                    (e.end, -1.)
                };
                used[link] = true;
                degree[child] = 0;
                degree[parent] -= 1;
                incident[parent] ^= link;
                if degree[parent] == 0 && !keep[parent] {
                    return None;
                }

                branches.push(Branch {
                    child,
                    parent,
                    link,
                    sign,
                });
                child = parent;
            }
        }
        let mut index = vec![None; n];
        let mut core = Vec::new();
        for &node in &plan.unknowns {
            if keep[node] || degree[node] > 0 {
                index[node] = Some(core.len());
                core.push(node);
            }
        }
        // Keep the full solve if pruning would save less than a quarter of the rows.
        if branches.len() * 4 < plan.unknowns.len()
            || branches.len() + core.len() != plan.unknowns.len()
        {
            return None;
        }
        let mut paths = Vec::new();
        for (i, e) in plan.endpoints.iter().enumerate() {
            if used[i] {
                continue;
            }
            paths.push(Path {
                start: e.start,
                end: e.end,
                link: i,
                u: None,
                v: None,
                off: None,
            });
        }
        if !Self::connected(&paths, &index, core.len()) {
            return None;
        }
        let pattern = lower_pattern(
            core.len(),
            paths.iter().filter_map(|path| {
                let u = index[path.start]?;
                let v = index[path.end]?;
                (u != v).then_some((u.min(v), u.max(v)))
            }),
        );
        let position = |i: usize| (i, pattern.col_ptr()[i]);
        for p in &mut paths {
            p.u = index[p.start].map(position);
            p.v = index[p.end].map(position);
            if let (Some((u, _)), Some((v, _))) = (p.u, p.v)
                && u != v
            {
                p.off = Some(find_csc_index(pattern.as_ref(), u.max(v), u.min(v))?);
            }
        }
        let solver = if core.is_empty() {
            None // Pure trees need no factorization.
        } else {
            let solver = LinearSolver::new(&pattern).ok()?;
            if !solver.simplicial() {
                return None;
            }
            Some(solver)
        };
        log::debug!(
            "reduction {} branches, {} retained, {} paths",
            branches.len(),
            core.len(),
            paths.len()
        );
        Some(Self {
            branches,
            paths,
            core,
            unbatched,
            solver,
            nnz: pattern.compute_nnz(),
        })
    }

    fn connected(paths: &[Path], index: &[Option<usize>], retained: usize) -> bool {
        // Only reservoir-connected components are eligible. Treat all reservoirs
        // as a single root. Closed links still have the same finite conductance
        // as in the full matrix and are kept as individual paths.
        let root = retained;
        let mut parents: Vec<_> = (0..=root).collect();
        fn find(parents: &mut [usize], mut i: usize) -> usize {
            while parents[i] != i {
                parents[i] = parents[parents[i]];
                i = parents[i];
            }
            i
        }
        for path in paths {
            let a = find(&mut parents, index[path.start].unwrap_or(root));
            let b = find(&mut parents, index[path.end].unwrap_or(root));
            parents[a.min(b)] = a.max(b);
        }
        (0..root).all(|i| find(&mut parents, i) == root)
    }

    /// Demands are constant over the Newton iterations of one report. Accumulate
    /// leaves first so the flow into each branch is its entire subtree demand.
    pub(super) fn prepare<'a, T: Lanes>(
        &self,
        buf: &'a mut Option<Workspace<T>>,
        n: usize,
        demand: impl Fn(usize) -> T,
    ) -> &'a mut Workspace<T> {
        let w = buf.get_or_insert_with(|| Workspace {
            linear: self.solver.as_ref().map(LinearSolver::scratch),
            withdrawals: vec![T::default(); n],
            values: vec![T::default(); self.nnz],
            rhs: vec![T::default(); self.core.len()],
        });
        for (i, d) in w.withdrawals.iter_mut().enumerate() {
            *d = demand(i);
        }
        for b in &self.branches {
            let q = w.withdrawals[b.child];
            w.withdrawals[b.parent] += q;
        }
        w
    }

    /// Re-evaluate the original constitutive laws for every link, including the eliminated branches.
    pub(super) fn coefficients<T: Lanes, const N: usize>(
        &self,
        plan: &SolvePlan,
        state: &SolverState,
        flows: &[T],
        g: &mut [T],
        y: &mut [T],
    ) {
        PipeLoss::batch::<N>(
            &plan.batched_pipes,
            &state.resistances,
            &state.statuses,
            |i, lane| flows[i].lane(lane),
            |i, lane, (a, b)| {
                g[i].set(lane, a);
                y[i].set(lane, b);
            },
        );
        for &(i, loss) in &self.unbatched {
            for lane in 0..N {
                let (a, b) = loss.coefficients(
                    flows[i].lane(lane),
                    state.resistances[i],
                    state.settings[i],
                    state.statuses[i],
                );
                g[i].set(lane, a);
                y[i].set(lane, b);
            }
        }
    }

    /// Assemble and solve only for the retained heads. A failed factorization
    /// leaves the original heads intact for the full solver's pivot recovery.
    pub(super) fn solve<T: Lanes>(
        &self,
        w: &mut Workspace<T>,
        heads: &mut [T],
        flows: &[T],
        g: &[T],
        y: &[T],
    ) -> bool {
        // Some networks (e.g. pure trees) have no remaining pivots to
        // diagnose an invalid gradient. Defer those to the original solver.
        if !g.iter().fold(true, |ok, &v| ok & v.valid_conductance()) {
            return false;
        }
        for (rhs, &node) in w.rhs.iter_mut().zip(&self.core) {
            *rhs = T::default() - w.withdrawals[node];
        }
        w.values.fill(T::default());
        for path in &self.paths {
            let i = path.link;
            let conductance = g[i];
            let offset = flows[i] - y[i];
            if let Some((u, diag)) = path.u {
                w.values[diag] += conductance;
                w.rhs[u] -= offset;
                if path.v.is_none() {
                    w.rhs[u] += conductance * heads[path.end];
                }
            }
            if let Some((v, diag)) = path.v {
                w.values[diag] += conductance;
                w.rhs[v] += offset;
                if path.u.is_none() {
                    w.rhs[v] += conductance * heads[path.start];
                }
            }
            if let Some(off) = path.off {
                w.values[off] -= conductance;
            }
        }
        if let (Some(solver), Some(linear)) = (&self.solver, &mut w.linear)
            && solver
                .solve_simplicial(&w.values, &mut w.rhs, linear)
                .is_err()
        {
            return false;
        }
        // Recover retained heads before descending into the attached trees.
        for (&node, &h) in self.core.iter().zip(&w.rhs) {
            heads[node] = h;
        }
        for b in self.branches.iter().rev() {
            let i = b.link;
            let drop =
                (w.withdrawals[b.child] - T::from(b.sign) * (flows[i] - y[i])) * g[i].recip();
            heads[b.child] = heads[b.parent] - drop;
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::hydraulicsolver::HydraulicSolver;
    use crate::solver::lanes::Pair;

    fn plan(network: &Network) -> SolvePlan {
        SolvePlan::new(&HydraulicSolver::new(network).unwrap(), network)
    }

    #[test]
    fn tree_needs_no_matrix_and_rejects_bad_conductance_in_either_lane() {
        let network = Network::from_file("tests/viscosity.inp").unwrap();
        let state = SolverState::new_with_initial_values(&network);
        let reduction = Reduction::new(&network, &plan(&network), &state).unwrap();
        assert_eq!(reduction.branches.len(), 2);
        assert!(reduction.solver.is_none());
        let mut buf = None;
        let work = reduction.prepare(&mut buf, 3, |i| {
            if i == network.node_map["J2"] {
                Pair([2., 4.])
            } else {
                Pair::default()
            }
        });
        let mut heads = vec![Pair::from(100.); 3];
        let zero = [Pair::default(); 2];
        for bad in [Pair([0., 1.]), Pair([1., f64::INFINITY]), Pair([1., -1.])] {
            assert!(!reduction.solve(work, &mut heads, &zero, &[Pair::from(1.), bad], &zero));
            assert!(heads.iter().all(|h| h.0 == [100., 100.]));
        }
        assert!(reduction.solve(
            work,
            &mut heads,
            &zero,
            &[Pair::from(2.), Pair::from(1.)],
            &zero
        ));
        assert_eq!(heads[network.node_map["R1"]].0, [100., 100.]);
        assert_eq!(heads[network.node_map["J1"]].0, [99., 98.]);
        assert_eq!(heads[network.node_map["J2"]].0, [97., 94.]);
    }

    #[test]
    fn unsupported_states_and_disconnected_nodes_use_full_solver() {
        let mut network = Network::from_file("tests/viscosity.inp").unwrap();
        let mut state = SolverState::new_with_initial_values(&network);
        state.statuses[0] = LinkStatus::TempClosed;
        assert!(Reduction::new(&network, &plan(&network), &state).is_none());
        state.statuses[0] = LinkStatus::Open;
        network.options.demand_model = DemandModel::PDA;
        assert!(Reduction::new(&network, &plan(&network), &state).is_none());
        network.options.demand_model = DemandModel::DDA;
        network.links.remove(0);
        let state = SolverState::new_with_initial_values(&network);
        assert!(Reduction::new(&network, &plan(&network), &state).is_none());
    }
}
