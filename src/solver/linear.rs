//! Sparse symmetric solves with a fixed Jacobian pattern.
//!
//! faer provides the elimination tree and fill pattern. For
//! simplicial factors the same entries are visited on every iteration, so we
//! record those visits once. Numerical solves then only touch the coefficients,
//! a dense work column and the factor. Supernodal systems stay with faer.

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
    Eliminate(super::elimination::Elimination),
    Columns(super::columns::ColumnPlan),
    Simplicial(SimplicialPlan),
    General(SymbolicSparseColMat<usize>),
}

pub(super) struct LinearScratch {
    pub(super) factor: Vec<f64>,
    pub(super) work: Vec<f64>,
    pub(super) x: Vec<f64>,
    buffer: MemBuffer,
}

impl LinearSolver {
    pub(super) fn new(pattern: &SymbolicSparseColMat<usize>) -> Result<Self, FaerError> {
        Self::with_order(pattern, SymmetricOrdering::Amd)
    }

    pub(super) fn with_network_order(
        pattern: &SymbolicSparseColMat<usize>,
        edges: impl Iterator<Item = (usize, usize)>,
    ) -> Result<Self, FaerError> {
        let n = pattern.ncols();
        let order = super::ordering::minimum_degree(n, edges);
        let mut inverse = vec![0; n];
        for (i, &j) in order.iter().enumerate() {
            inverse[j] = i;
        }
        let perm = faer::perm::PermRef::new_checked(&order, &inverse, n);
        Self::with_order(pattern, SymmetricOrdering::Custom(perm))
    }

    fn with_order(
        pattern: &SymbolicSparseColMat<usize>,
        order: SymmetricOrdering<'_, usize>,
    ) -> Result<Self, FaerError> {
        let custom = matches!(order, SymmetricOrdering::Custom(_));
        let symbolic =
            factorize_symbolic_cholesky(pattern.as_ref(), Side::Lower, order, Default::default())?;
        let plan = match symbolic.raw() {
            SymbolicCholeskyRaw::Simplicial(l) if custom && l.len_val() <= u32::MAX as usize => {
                let (_, inverse) = symbolic.perm().unwrap().arrays();
                Plan::Columns(super::columns::ColumnPlan::new(
                    pattern,
                    inverse,
                    l.col_ptr(),
                    l.row_idx(),
                ))
            }
            // A lower CSC Jacobian has one diagonal per column and no
            // duplicates. Its entries and the unknowns both fit in the
            // factor, so its nonzero count bounds all compact indices.
            SymbolicCholeskyRaw::Simplicial(l) if l.len_val() <= u32::MAX as usize => {
                let (_, inverse) = symbolic.perm().unwrap().arrays();
                if let Some(e) =
                    super::elimination::Elimination::new(pattern, inverse, l.col_ptr(), l.row_idx())
                {
                    Plan::Eliminate(e)
                } else {
                    Plan::Simplicial(SimplicialPlan::new(
                        pattern,
                        inverse,
                        l.col_ptr(),
                        l.row_idx(),
                    ))
                }
            }
            _ => Plan::General(pattern.clone()),
        };
        Ok(Self { symbolic, plan })
    }

    pub(super) fn precise(&self) -> bool {
        matches!(self.plan, Plan::Columns(_))
    }
    /// Maps each permuted unknown back to its original position.
    pub fn permutation(&self) -> &[usize] {
        self.symbolic.perm().unwrap().arrays().0
    }

    pub(super) fn scratch(&self) -> LinearScratch {
        let (size, req) = match &self.plan {
            Plan::Eliminate(_) | Plan::Simplicial(_) | Plan::Columns(_) => {
                (self.symbolic.nrows(), StackReq::empty())
            }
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
            factor: vec![0.0; self.symbolic.len_val()],
            x: vec![0.0; size],
            work: vec![0.0; size],
            buffer: MemBuffer::new(req),
        }
    }

    #[inline]
    fn forward_row(entries: &[(u32, u32)], factor: &[f64], x: &[f64], mut y: f64) -> f64 {
        for &(j, p) in entries {
            y -= factor[p as usize] * x[j as usize];
        }
        y
    }

    pub(super) fn solve(
        &self,
        values: &[f64],
        rhs: &mut [f64],
        scratch: &mut LinearScratch,
    ) -> Result<(), LltError> {
        match &self.plan {
            Plan::Eliminate(plan) => return plan.solve(values, rhs, self.permutation(), scratch),
            Plan::Columns(plan) => return plan.solve(values, rhs, self.permutation(), scratch),
            Plan::Simplicial(plan) => {
                let perm = self.permutation();
                plan.factorize_and_forward_solve(values, rhs, perm, scratch)?;
                plan.backward_solve(&scratch.factor, rhs, perm, &mut scratch.x);
            }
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
    rows: Vec<Row>,
    // (permuted column, value index in the original Jacobian)
    input: Vec<(u32, u32)>,
    steps: Vec<Step>,
    columns: Vec<u32>,
    // (column, factor value index) in substitution order
    forward: Vec<(u32, u32)>,
    indices: Vec<u32>,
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
            columns: col_ptr.iter().map(|&i| i as u32).collect(),
            forward,
            indices: row_idx.iter().map(|&i| i as u32).collect(),
        }
    }

    fn factorize_and_forward_solve(
        &self,
        values: &[f64],
        rhs: &[f64],
        perm: &[usize],
        scratch: &mut LinearScratch,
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
                let lkj =
                    (0.0 + values[self.input[begin].1 as usize]) * factor[step.start as usize];
                factor[step.target as usize] = lkj;
                d -= lkj * lkj;
                y -= lkj * x[step.column as usize];
            } else if row.end_steps as usize != start {
                for &(j, p) in &self.input[begin..row.end_input as usize] {
                    work[j as usize] = 0.0 + values[p as usize];
                }
                for step in &self.steps[start..row.end_steps as usize] {
                    let j = step.column as usize;
                    let col = step.start as usize;
                    let pos = step.target as usize;
                    let lkj = work[j] * factor[col];
                    work[j] = 0.0;
                    for t in col + 1..pos {
                        work[self.indices[t] as usize] -= factor[t] * lkj;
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
            if d <= 0.0 || d.is_nan() {
                return Err(NonPositivePivot { index: k + 1 }.into());
            }
            // Both triangular solves multiply by this reciprocal. Fuse
            // the forward solve into factorization while the row is hot.
            let inv = d.sqrt().recip();
            factor[self.columns[k] as usize] = inv;
            x[k] = y * inv;
            begin = row.end_input as usize;
            start = row.end_steps as usize;
        }
        Ok(())
    }

    fn backward_solve(&self, factor: &[f64], rhs: &mut [f64], perm: &[usize], x: &mut [f64]) {
        for (k, bounds) in self.columns.windows(2).enumerate().rev() {
            let col = bounds[0] as usize;
            let end = bounds[1] as usize;
            let mut sum = 0.0;
            for (&i, &lik) in self.indices[col + 1..end]
                .iter()
                .zip(&factor[col + 1..end])
                .rev()
            {
                sum += lik * x[i as usize];
            }
            x[k] = (x[k] - sum) * factor[col];
            rhs[perm[k]] = x[k];
        }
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
    fn sparse_plans_recover_after_a_bad_pivot() {
        for column in [false, true] {
            let a = matrix(if column { 83 } else { 23 }, false);
            let n = a.nrows();
            let pattern = a.symbolic().to_owned().unwrap();
            let edges = (0..n).flat_map(|j| {
                pattern.row_idx()[pattern.col_ptr()[j] + 1..pattern.col_ptr()[j + 1]]
                    .iter()
                    .map(move |&i| (j, i))
            });
            let plan = if column {
                LinearSolver::with_network_order(&pattern, edges)
            } else {
                LinearSolver::new(&pattern)
            }
            .unwrap();
            assert!(matches!(
                (&plan.plan, column),
                (Plan::Columns(_), true) | (Plan::Eliminate(_), false)
            ));
            let mut scratch = plan.scratch();
            let mut rhs: Vec<_> = (0..n).map(|i| i as f64).collect();
            let original = rhs.clone();
            let mut bad = a.val().to_vec();
            let pivot = n / 2;
            bad[pattern.col_ptr()[plan.permutation()[pivot]]] = -1.0;
            assert!(
                matches!(plan.solve(&bad,&mut rhs,&mut scratch), Err(LltError::Numeric(NonPositivePivot{index})) if index==pivot+1)
            );
            assert_eq!(rhs, original);

            plan.solve(a.val(), &mut rhs, &mut scratch).unwrap();
            let reference = Llt::try_new_with_symbolic(
                SymbolicLlt::try_new(a.symbolic(), Side::Lower).unwrap(),
                a.as_ref(),
                Side::Lower,
            )
            .unwrap()
            .solve(&Mat::from_fn(n, 1, |i, _| original[i]));
            for (i, &value) in rhs.iter().enumerate() {
                assert!((value - reference[(i, 0)]).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn repeated_solves_and_pivot_recovery_match_faer() {
        for (n, dense) in [(1, false), (83, false), (192, true)] {
            let a = matrix(n, dense);
            let plan = LinearSolver::new(&a.symbolic().to_owned().unwrap()).unwrap();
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
