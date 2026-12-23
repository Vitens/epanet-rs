//! Sparse Cholesky solves with a fixed Jacobian pattern.
//!
//! faer provides the AMD permutation, elimination tree and fill pattern. For
//! simplicial factors the same entries are visited on every iteration, so we
//! record those visits once. For large, sparse factors we can also precompute
//! where each column updates its successors. Supernodal systems stay with faer.

use super::lanes::Lanes;
#[cfg(test)]
use super::lanes::Pair;
use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot;
use faer::sparse::linalg::LltError;
use faer::sparse::linalg::cholesky::{
    SymbolicCholesky, SymbolicCholeskyRaw, SymmetricOrdering, factorize_symbolic_cholesky,
};
use faer::sparse::{FaerError, SparseColMatRef, SymbolicSparseColMat};
use faer::{Conj, MatMut, Side};

/// Reusable sparse Cholesky analysis for a fixed network topology.
pub struct LinearSolver {
    symbolic: SymbolicCholesky<usize>,
    plan: Plan,
}

enum Plan {
    Simplicial(SimplicialPlan),
    General(SymbolicSparseColMat<usize>),
}

pub(super) struct LinearScratch<T = f64> {
    factor: Vec<T>,
    work: Vec<T>,
    x: Vec<T>,
    buffer: MemBuffer,
}

impl LinearSolver {
    pub(super) fn new(
        pattern: &SymbolicSparseColMat<usize>,
        extended: bool,
    ) -> Result<Self, FaerError> {
        let symbolic = factorize_symbolic_cholesky(
            pattern.as_ref(),
            Side::Lower,
            SymmetricOrdering::Amd,
            Default::default(),
        )?;
        let plan = match symbolic.raw() {
            // A lower CSC Jacobian has one diagonal per column and no
            // duplicates. Its entries and the unknowns both fit in the
            // factor, so its nonzero count bounds all compact indices.
            SymbolicCholeskyRaw::Simplicial(l) if l.len_val() <= u32::MAX as usize => {
                let (_, inverse) = symbolic.perm().unwrap().arrays();
                Plan::Simplicial(SimplicialPlan::new(
                    pattern,
                    inverse,
                    l.col_ptr(),
                    l.row_idx(),
                    extended,
                ))
            }
            _ => Plan::General(pattern.clone()),
        };
        Ok(Self { symbolic, plan })
    }

    /// Maps each AMD-ordered unknown back to its original position.
    pub fn permutation(&self) -> &[usize] {
        self.symbolic.perm().unwrap().arrays().0
    }

    pub(super) fn scratch<T: Lanes>(&self) -> LinearScratch<T> {
        let (size, req) = match &self.plan {
            Plan::Simplicial(_) => (self.symbolic.nrows(), StackReq::empty()),
            Plan::General(_) => {
                let par = faer::get_global_parallelism();
                (
                    0,
                    StackReq::or(
                        self.symbolic
                            .factorize_numeric_llt_scratch::<f64>(par, Default::default()),
                        self.symbolic.solve_in_place_scratch::<f64>(1, par),
                    ),
                )
            }
        };
        LinearScratch {
            factor: vec![T::default(); self.symbolic.len_val()],
            x: vec![T::default(); size],
            work: match &self.plan {
                Plan::Simplicial(p) if matches!(p.elimination, Elimination::Rows(_)) => {
                    vec![T::default(); size]
                }
                _ => Vec::new(),
            },
            buffer: MemBuffer::new(req),
        }
    }

    /// Reuse a numeric factor for independent right-hand sides. Only a
    /// simplicial factor uses our reciprocal-diagonal storage convention.
    pub(super) fn factor(
        &self,
        values: &[f64],
        rhs: &[f64],
        mut scratch: LinearScratch,
    ) -> Option<Vec<f64>> {
        let Plan::Simplicial(plan) = &self.plan else {
            return None;
        };
        plan.factorize_and_forward_solve(values, rhs, self.permutation(), &mut scratch)
            .ok()?;
        Some(scratch.factor)
    }

    pub(super) fn solve_factored<T: Lanes>(
        &self,
        factor: &[f64],
        rhs: &mut [T],
        scratch: &mut LinearScratch<T>,
    ) {
        let Plan::Simplicial(plan) = &self.plan else {
            unreachable!()
        };
        let perm = self.permutation();
        let x = &mut scratch.x;
        for (value, &p) in x.iter_mut().zip(perm) {
            *value = rhs[p];
        }
        // Scatter in increasing column order, the same order used to
        // accumulate each row of the triangular solve.
        for (k, bounds) in plan.columns.windows(2).enumerate() {
            let start = bounds[0] as usize;
            let y = x[k] * T::from(factor[start]);
            x[k] = y;
            for i in start + 1..bounds[1] as usize {
                x[plan.indices[i] as usize] -= T::from(factor[i]) * y;
            }
        }
        plan.backward_solve(factor, rhs, perm, x);
    }

    #[inline]
    fn forward_row<T: Lanes, F: Copy + Into<T>>(
        entries: &[(u32, u32)],
        factor: &[F],
        x: &[T],
        mut y: T,
    ) -> T {
        for &(j, p) in entries {
            y -= factor[p as usize].into() * x[j as usize];
        }
        y
    }

    pub(super) fn simplicial(&self) -> bool {
        matches!(self.plan, Plan::Simplicial(_))
    }

    pub(super) fn solve_simplicial<T: Lanes>(
        &self,
        values: &[T],
        rhs: &mut [T],
        scratch: &mut LinearScratch<T>,
    ) -> Result<(), LltError> {
        let Plan::Simplicial(plan) = &self.plan else {
            unreachable!()
        };
        let perm = self.permutation();
        plan.factorize_and_forward_solve(values, rhs, perm, scratch)?;
        plan.backward_solve(&scratch.factor, rhs, perm, &mut scratch.x);
        Ok(())
    }

    pub(super) fn solve(
        &self,
        values: &[f64],
        rhs: &mut [f64],
        scratch: &mut LinearScratch,
    ) -> Result<(), LltError> {
        match &self.plan {
            Plan::Simplicial(_) => self.solve_simplicial(values, rhs, scratch)?,
            Plan::General(pattern) => {
                let par = faer::get_global_parallelism();
                let stack = MemStack::new(&mut scratch.buffer);
                let llt = self.symbolic.factorize_numeric_llt(
                    &mut scratch.factor,
                    SparseColMatRef::new(pattern.as_ref(), values),
                    Side::Lower,
                    Default::default(),
                    par,
                    stack,
                    Default::default(),
                )?;
                let n = rhs.len();
                llt.solve_in_place_with_conj(
                    Conj::No,
                    MatMut::from_column_major_slice_mut(rhs, n, 1),
                    par,
                    stack,
                );
            }
        }
        Ok(())
    }
}

struct SimplicialPlan {
    columns: Vec<u32>,
    indices: Vec<u32>,
    elimination: Elimination,
}

enum Elimination {
    Rows(RowPlan),
    Columns(ColumnPlan),
}

struct RowPlan {
    rows: Vec<Row>,
    // (permuted column, value index in the original Jacobian)
    input: Vec<(u32, u32)>,
    steps: Vec<Step>,
    // (column, factor value index) in substitution order
    forward: Vec<(u32, u32)>,
}

/// Off-diagonal destinations for the rank-one update from each pivot.
/// Dense columns have quadratically many pairs, so bound the table before
/// allocating and use the row traversal when fill is too high.
struct ColumnPlan {
    input: Vec<u32>,
    updates: Vec<u32>,
}

impl ColumnPlan {
    fn new(
        pattern: &SymbolicSparseColMat<usize>,
        inverse: &[usize],
        col_ptr: &[usize],
        row_idx: &[usize],
    ) -> Option<Self> {
        let mut count = 0usize;
        for edges in col_ptr.windows(2) {
            let degree = edges[1] - edges[0] - 1;
            let pairs = degree.checked_mul(degree.saturating_sub(1))? / 2;
            count = count.checked_add(pairs)?;
            if count > row_idx.len().saturating_mul(2) {
                return None;
            }
        }
        let position = |col: usize, row: usize| {
            let start = col_ptr[col];
            let offset = row_idx[start..col_ptr[col + 1]].binary_search(&row).ok()?;
            Some((start + offset) as u32)
        };
        let mut input = Vec::with_capacity(pattern.compute_nnz());
        for (j, &pj) in inverse.iter().enumerate() {
            for &i in &pattern.row_idx()[pattern.col_ptr()[j]..pattern.col_ptr()[j + 1]] {
                let pi = inverse[i];
                input.push(position(pj.min(pi), pj.max(pi))?);
            }
        }
        let mut updates = Vec::with_capacity(count);
        for edges in col_ptr.windows(2) {
            let below = &row_idx[edges[0] + 1..edges[1]];
            for (i, &col) in below.iter().enumerate() {
                for &row in &below[i + 1..] {
                    updates.push(position(col, row)?);
                }
            }
        }
        Some(Self { input, updates })
    }

    /// Right-looking Cholesky. Visit one pivot at a time, subtract its
    /// outer product from the trailing matrix and advance the RHS in place.
    /// This changes rounding relative to the row traversal.
    fn solve<T: Lanes>(
        &self,
        plan: &SimplicialPlan,
        values: &[T],
        rhs: &[T],
        perm: &[usize],
        scratch: &mut LinearScratch<T>,
    ) -> Result<(), LltError> {
        let LinearScratch { factor, x, .. } = scratch;
        factor.fill(T::default());
        for (&slot, &v) in self.input.iter().zip(values) {
            factor[slot as usize] = v;
        }
        for (v, &p) in x.iter_mut().zip(perm) {
            *v = rhs[p];
        }
        let mut next = 0;
        for (k, bounds) in plan.columns.windows(2).enumerate() {
            let col = bounds[0] as usize;
            let end = bounds[1] as usize;
            let d = factor[col];
            if !d.positive() {
                return Err(NonPositivePivot { index: k + 1 }.into());
            }
            let inv = d.inv_sqrt();
            factor[col] = inv;
            let y = x[k] * inv;
            x[k] = y;
            // The entries below the pivot only affect later columns.
            // Separate them so the compiler can retain the scaled values.
            let (done, trailing) = factor.split_at_mut(end);
            let below = &mut done[col + 1..];
            let rows = &plan.indices[col + 1..end];
            let mut update = |n: usize| {
                for i in 0..n {
                    let j = rows[i] as usize;
                    let v = below[i] * inv;
                    below[i] = v;
                    x[j] -= v * y;
                    trailing[plan.columns[j] as usize - end] -= v * v;
                }
                for i in 0..n {
                    for j in i + 1..n {
                        trailing[self.updates[next] as usize - end] -= below[i] * below[j];
                        next += 1;
                    }
                }
            };
            // Most columns have at most four entries below the diagonal.
            match rows.len() {
                0 => (),
                1 => update(1),
                2 => update(2),
                3 => update(3),
                4 => update(4),
                n => update(n),
            }
        }
        debug_assert_eq!(next, self.updates.len());
        Ok(())
    }
}

#[derive(Clone, Default)]
struct Row {
    diagonal: u32,
    end_input: u32,
    end_steps: u32,
}

/// L[k, column] is stored at target, with the reciprocal diagonal at start.
struct Step {
    column: u32,
    start: u32,
    target: u32,
}

impl SimplicialPlan {
    fn new(
        pattern: &SymbolicSparseColMat<usize>,
        inverse: &[usize],
        col_ptr: &[usize],
        row_idx: &[usize],
        extended: bool,
    ) -> Self {
        // Amortize the update table over multiple reports. A single report
        // retains the original elimination order and rounding.
        let elimination = if extended
            && pattern.ncols() >= 256
            && let Some(plan) = ColumnPlan::new(pattern, inverse, col_ptr, row_idx)
        {
            Elimination::Columns(plan)
        } else {
            Elimination::Rows(RowPlan::new(pattern, inverse, col_ptr, row_idx))
        };
        Self {
            columns: col_ptr.iter().map(|&i| i as u32).collect(),
            indices: row_idx.iter().map(|&i| i as u32).collect(),
            elimination,
        }
    }

    fn factorize_and_forward_solve<T: Lanes>(
        &self,
        values: &[T],
        rhs: &[T],
        perm: &[usize],
        scratch: &mut LinearScratch<T>,
    ) -> Result<(), LltError> {
        match &self.elimination {
            Elimination::Rows(plan) => plan.solve(self, values, rhs, perm, scratch),
            Elimination::Columns(plan) => plan.solve(self, values, rhs, perm, scratch),
        }
    }

    fn backward_solve<T: Lanes, F: Copy + Into<T>>(
        &self,
        factor: &[F],
        rhs: &mut [T],
        perm: &[usize],
        x: &mut [T],
    ) {
        for (k, bounds) in self.columns.windows(2).enumerate().rev() {
            let col = bounds[0] as usize;
            let end = bounds[1] as usize;
            let mut sum = T::default();
            for (&i, &lik) in self.indices[col + 1..end]
                .iter()
                .zip(&factor[col + 1..end])
                .rev()
            {
                sum += lik.into() * x[i as usize];
            }
            x[k] = (x[k] - sum) * factor[col].into();
            rhs[perm[k]] = x[k];
        }
    }
}

impl RowPlan {
    fn new(
        pattern: &SymbolicSparseColMat<usize>,
        inverse: &[usize],
        col_ptr: &[usize],
        row_idx: &[usize],
    ) -> Self {
        let n = pattern.ncols();
        // Permute to upper CSC in original entry order, as in faer's
        // unsorted self-adjoint permutation. Diagonals are stored separately.
        let mut rows = vec![Row::default(); n];
        let mut counts = vec![0; n];
        for (j, &pj) in inverse.iter().enumerate() {
            rows[pj].diagonal = pattern.col_ptr()[j] as u32;
            for &i in &pattern.row_idx()[pattern.col_ptr()[j] + 1..pattern.col_ptr()[j + 1]] {
                counts[pj.max(inverse[i])] += 1;
            }
        }
        let mut end = 0;
        for (row, next) in rows.iter_mut().zip(&mut counts) {
            let count = *next;
            *next = end;
            end += count;
            row.end_input = end as u32;
        }
        let mut input = vec![(0, 0); end];
        for (j, &pj) in inverse.iter().enumerate() {
            for p in (pattern.col_ptr()[j] + 1)..pattern.col_ptr()[j + 1] {
                let pi = inverse[pattern.row_idx()[p]];
                let next = &mut counts[pi.max(pj)];
                input[*next] = (pi.min(pj) as u32, p as u32);
                *next += 1;
            }
        }

        // For each row visit the elimination tree paths in reverse order
        // of discovery, preserving the floating-point accumulation order.
        // The parent is the first off-diagonal row of a factor column.
        let mut steps = Vec::with_capacity(row_idx.len() - n);
        let mut visited = vec![usize::MAX; n];
        let mut position = col_ptr[..n].to_vec();
        let mut begin = 0;
        for (k, row) in rows.iter_mut().enumerate() {
            visited[k] = k;
            let first = steps.len();
            for &(i, _) in &input[begin..row.end_input as usize] {
                let mut j = i as usize;
                let path = steps.len();
                while visited[j] != k {
                    visited[j] = k;
                    position[j] += 1;
                    debug_assert_eq!(row_idx[position[j]], k);
                    steps.push(Step {
                        column: j as u32,
                        start: col_ptr[j] as u32,
                        target: position[j] as u32,
                    });
                    j = row_idx[col_ptr[j] + 1];
                }
                steps[path..].reverse();
            }
            steps[first..].reverse();
            row.end_steps = steps.len() as u32;
            begin = row.end_input as usize;
        }
        debug_assert_eq!(steps.len(), row_idx.len() - n);

        // Forward substitution processes these same entries by increasing
        // column index, which need not match the elimination tree traversal.
        let mut forward = vec![(0, 0); steps.len()];
        let mut next = counts;
        if n != 0 {
            next[0] = 0;
            for (p, row) in next[1..].iter_mut().zip(&rows) {
                *p = row.end_steps as usize;
            }
        }
        for col in 0..n {
            let start = col_ptr[col] + 1;
            for (i, &row) in row_idx[start..col_ptr[col + 1]].iter().enumerate() {
                forward[next[row]] = (col as u32, (start + i) as u32);
                next[row] += 1;
            }
        }
        Self {
            rows,
            input,
            steps,
            forward,
        }
    }

    fn solve<T: Lanes>(
        &self,
        plan: &SimplicialPlan,
        values: &[T],
        rhs: &[T],
        perm: &[usize],
        scratch: &mut LinearScratch<T>,
    ) -> Result<(), LltError> {
        let LinearScratch {
            factor, work, x, ..
        } = scratch;
        let mut begin = 0;
        let mut start = 0;
        for (k, row) in self.rows.iter().enumerate() {
            let mut d = values[row.diagonal as usize];
            let mut y = rhs[perm[k]];
            if row.end_steps as usize == start + 1 {
                // A row with one predecessor cannot have fill-in. Its
                // only off-diagonal is directly available in the input.
                let step = &self.steps[start];
                let lkj = (T::default() + values[self.input[begin].1 as usize])
                    * factor[step.start as usize];
                factor[step.target as usize] = lkj;
                d -= lkj * lkj;
                y -= lkj * x[step.column as usize];
            } else if row.end_steps as usize != start {
                for &(j, p) in &self.input[begin..row.end_input as usize] {
                    work[j as usize] = T::default() + values[p as usize];
                }
                for step in &self.steps[start..row.end_steps as usize] {
                    let j = step.column as usize;
                    let col = step.start as usize;
                    let pos = step.target as usize;
                    let lkj = work[j] * factor[col];
                    work[j] = T::default();
                    for t in col + 1..pos {
                        work[plan.indices[t] as usize] -= factor[t] * lkj;
                    }
                    d -= lkj * lkj;
                    factor[pos] = lkj;
                }
                y = LinearSolver::forward_row(
                    &self.forward[start..row.end_steps as usize],
                    factor,
                    x,
                    y,
                );
            }
            // All touched work entries have been consumed and cleared.
            // A retry after grounding a node can reuse this scratch.
            if !d.positive() {
                return Err(NonPositivePivot { index: k + 1 }.into());
            }
            // Both triangular solves multiply by this reciprocal. Fuse
            // the forward solve into factorization while the row is hot.
            let inv = d.inv_sqrt();
            factor[plan.columns[k] as usize] = inv;
            x[k] = y * inv;
            begin = row.end_input as usize;
            start = row.end_steps as usize;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::prelude::*;
    use faer::sparse::linalg::solvers::{Llt, SymbolicLlt};
    use faer::sparse::{SparseColMat, Triplet};

    // Cycles force fill-in. The dense case takes faer's supernodal path.
    fn matrix(n: usize, dense: bool) -> SparseColMat<usize, f64> {
        let mut entries = Vec::new();
        for j in 0..n {
            entries.push(Triplet::new(j, j, n as f64 + 0.7));
            for i in j + 1..n {
                if dense || i == j + 1 || (j * 17 + i * 31) % 29 == 0 {
                    entries.push(Triplet::new(i, j, -((i + j) as f64 / (2 * n) as f64)));
                }
            }
        }
        SparseColMat::try_new_from_triplets(n, n, &entries).unwrap()
    }

    #[test]
    fn sparse_columns_match_faer_and_reuse_factors_after_a_bad_pivot() {
        // A chain with short cross-links exercises fill-in, long columns,
        // and the small column cases in the same factorization.
        let n = 512;
        let mut entries = Vec::new();
        for j in 0..n {
            entries.push(Triplet::new(j, j, 12.0));
            for delta in 1..=6 {
                // A seven-node clique guarantees at least one long column
                // regardless of the ordering selected by AMD.
                if j + delta < n
                    && (j + delta < 7 || delta == 1 || (j % 3 != 0 && matches!(delta, 2 | 5)))
                {
                    entries.push(Triplet::new(j + delta, j, -1.0 / delta as f64));
                }
            }
        }
        let a = SparseColMat::<usize, f64>::try_new_from_triplets(n, n, &entries).unwrap();
        let solver = LinearSolver::new(&a.symbolic().to_owned().unwrap(), true).unwrap();
        let single = LinearSolver::new(&a.symbolic().to_owned().unwrap(), false).unwrap();
        assert!(matches!(
            single.plan,
            Plan::Simplicial(SimplicialPlan {
                elimination: Elimination::Rows(_),
                ..
            })
        ));
        let Plan::Simplicial(plan) = &solver.plan else {
            panic!("expected sparse matrix")
        };
        assert!(matches!(plan.elimination, Elimination::Columns(_)));
        assert!(plan.columns.windows(2).any(|p| p[1] - p[0] > 5));

        let mut scratch = solver.scratch();
        let mut values = a.val().to_vec();
        let b: Vec<_> = (0..n).map(|i| (i as f64 - 17.0) / 3.2).collect();
        let mut rhs = b.clone();
        let pivot = a.symbolic().col_ptr()[solver.permutation()[n - 1]];
        values[pivot] = -1.;
        assert!(matches!(
            solver.solve(&values, &mut rhs, &mut scratch),
            Err(LltError::Numeric(NonPositivePivot {index})) if index == n
        ));
        assert_eq!(rhs, b);

        solver.solve(a.val(), &mut rhs, &mut scratch).unwrap();
        let llt = Llt::try_new_with_symbolic(
            SymbolicLlt::try_new(a.symbolic(), Side::Lower).unwrap(),
            a.as_ref(),
            Side::Lower,
        )
        .unwrap();
        let reference = llt.solve(&Mat::from_fn(n, 1, |i, _| b[i]));
        let factor = solver.factor(a.val(), &b, scratch).unwrap();
        let mut pair: Vec<_> = b.iter().map(|&v| Pair([v, -v])).collect();
        let mut reused = pair.clone();
        let paired_values: Vec<_> = a.val().iter().map(|&v| Pair([v, v])).collect();
        let mut workspace = solver.scratch();
        solver
            .solve_simplicial(&paired_values, &mut pair, &mut workspace)
            .unwrap();
        solver.solve_factored(&factor, &mut reused, &mut workspace);
        for i in 0..n {
            assert!((rhs[i] - reference[(i, 0)]).abs() < 1e-12);
            assert_eq!(pair[i].0, [rhs[i], -rhs[i]]);
            assert_eq!(reused[i].0, pair[i].0);
        }
    }

    #[test]
    fn paired_solves_match_independent_systems_and_flag_either_bad_pivot() {
        let n = 83;
        let a = matrix(n, false);
        let solver = LinearSolver::new(&a.symbolic().to_owned().unwrap(), true).unwrap();
        let mut scratch = solver.scratch();
        let mut values: Vec<_> = a.val().iter().map(|&v| Pair([v, v * 1.25])).collect();
        let b: Vec<_> = (0..n).map(|i| Pair([i as f64, 15.0 - i as f64])).collect();
        let pivot = a.symbolic().col_ptr()[solver.permutation()[n - 1]];
        for lane in 0..2 {
            let good = values[pivot].0[lane];
            values[pivot].0[lane] = -1.0;
            assert!(matches!(
                solver.solve_simplicial(&values, &mut b.clone(), &mut scratch),
                Err(LltError::Numeric(NonPositivePivot { index })) if index == n
            ));
            values[pivot].0[lane] = good;
        }
        let mut actual = b.clone();
        solver
            .solve_simplicial(&values, &mut actual, &mut scratch)
            .unwrap();
        for lane in 0..2 {
            let matrix: Vec<_> = values.iter().map(|v| v.0[lane]).collect();
            let mut rhs: Vec<_> = b.iter().map(|v| v.0[lane]).collect();
            solver
                .solve(&matrix, &mut rhs, &mut solver.scratch())
                .unwrap();
            for (pair, scalar) in actual.iter().zip(rhs) {
                assert_eq!(pair.0[lane].to_bits(), scalar.to_bits());
            }
        }
    }

    #[test]
    fn repeated_solves_and_pivot_recovery_match_faer() {
        for (n, dense) in [(1, false), (83, false), (192, true)] {
            let a = matrix(n, dense);
            let plan = LinearSolver::new(&a.symbolic().to_owned().unwrap(), true).unwrap();
            let reference = SymbolicLlt::try_new(a.symbolic(), Side::Lower).unwrap();
            let mut scratch = plan.scratch();
            let last = plan.permutation()[n - 1];
            let diagonal = a.symbolic().col_ptr()[last];
            let mut values = a.val().to_vec();
            for d in [n as f64 + 0.7, -1.0, n as f64 + 1.3] {
                values[diagonal] = d;
                let b: Vec<_> = (0..n).map(|i| (i as f64 - 17.0) / 3.2).collect();
                let mut rhs = b.clone();
                let result = plan.solve(&values, &mut rhs, &mut scratch);
                let jac = SparseColMatRef::new(a.symbolic(), &values);
                match Llt::try_new_with_symbolic(reference.clone(), jac, Side::Lower) {
                    Ok(llt) => {
                        result.unwrap();
                        let x = llt.solve(&Mat::from_fn(n, 1, |i, _| b[i]));
                        for i in 0..n {
                            assert_eq!(rhs[i].to_bits(), x[(i, 0)].to_bits());
                        }
                    }
                    Err(LltError::Numeric(NonPositivePivot { index })) => {
                        assert!(
                            matches!(result, Err(LltError::Numeric(NonPositivePivot { index: p })) if p == index)
                        );
                        assert_eq!(rhs, b);
                    }
                    Err(e) => panic!("unexpected factorization failure: {e:?}"),
                }
            }
        }
    }
}
