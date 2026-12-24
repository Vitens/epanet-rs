//! Right-looking LDLᵀ with a fixed elimination schedule for sparse hydraulic systems.
use super::linear::LinearScratch;
use faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot;
use faer::sparse::SymbolicSparseColMat;
use faer::sparse::linalg::LltError;
pub(super) struct Elimination {
    columns: Vec<u32>,
    rows: Vec<u32>,
    inputs: Vec<u32>,
    targets: Vec<u32>,
}
impl Elimination {
    pub fn new(
        pattern: &SymbolicSparseColMat<usize>,
        inverse: &[usize],
        columns: &[usize],
        rows: &[usize],
    ) -> Option<Self> {
        let n = inverse.len();
        // For diagonal or more highly connected systems the extra scatter
        // schedule offers little benefit. Limit it to sparse graphs with
        // average degree at most four, and cap storage even after fill-in.
        if rows.len() == n || pattern.compute_nnz() > n.saturating_mul(3) {
            return None;
        }
        let mut inputs = vec![0; pattern.compute_nnz()];
        let locate = |col: usize, row: usize| {
            columns[col]
                + rows[columns[col]..columns[col + 1]]
                    .binary_search(&row)
                    .unwrap()
        };
        for (j, &pj) in inverse.iter().enumerate() {
            for p in pattern.col_ptr()[j]..pattern.col_ptr()[j + 1] {
                let pi = inverse[pattern.row_idx()[p]];
                inputs[p] = locate(pi.min(pj), pi.max(pj)) as u32;
            }
        }
        let mut targets = Vec::new();
        for j in 0..n {
            let col = &rows[columns[j] + 1..columns[j + 1]];
            let extra = col.len().checked_mul(col.len().saturating_sub(1))? / 2;
            if targets.len().checked_add(extra)? > rows.len().saturating_mul(4) {
                return None;
            }
            for (i, &r) in col.iter().enumerate() {
                for &k in &col[i + 1..] {
                    targets.push(locate(r, k) as u32);
                }
            }
        }
        Some(Self {
            columns: columns.iter().map(|&x| x as u32).collect(),
            rows: rows.iter().map(|&x| x as u32).collect(),
            inputs,
            targets,
        })
    }
    pub fn solve(
        &self,
        values: &[f64],
        rhs: &mut [f64],
        perm: &[usize],
        scratch: &mut LinearScratch,
    ) -> Result<(), LltError> {
        let LinearScratch { factor, x, .. } = scratch;
        factor.fill(0.);
        for (&slot, &v) in self.inputs.iter().zip(values) {
            factor[slot as usize] = v;
        }
        for (v, &i) in x.iter_mut().zip(perm) {
            *v = rhs[i];
        }
        // Each column updates the trailing submatrix and forward solve
        // together. The diagonal locations are known from the column
        // pointers, so only off-diagonal update targets need storing.
        let mut cursor = 0;
        for (j, bounds) in self.columns.windows(2).enumerate() {
            let col = bounds[0] as usize;
            let end = bounds[1] as usize;
            let d = factor[col];
            if d <= 0. || d.is_nan() {
                return Err(NonPositivePivot { index: j + 1 }.into());
            }
            let inv = 1. / d;
            let y = x[j];
            x[j] = y * inv;
            for k in col + 1..end {
                let r = self.rows[k] as usize;
                let diag = self.columns[r] as usize;
                let a = factor[k];
                let l = a * inv;
                factor[k] = l;
                x[r] = (-l).mul_add(y, x[r]);
                factor[diag] = (-l).mul_add(a, factor[diag]);
                for i in k + 1..end {
                    let target = self.targets[cursor] as usize;
                    cursor += 1;
                    factor[target] = (-l).mul_add(factor[i], factor[target]);
                }
            }
        }
        for (j, bounds) in self.columns.windows(2).enumerate().rev() {
            let mut b = x[j];
            for k in bounds[0] as usize + 1..bounds[1] as usize {
                b = (-factor[k]).mul_add(x[self.rows[k] as usize], b);
            }
            x[j] = b;
            rhs[perm[j]] = b;
        }
        Ok(())
    }
}
