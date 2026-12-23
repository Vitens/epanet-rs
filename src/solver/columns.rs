//! Column-oriented Cholesky for weakly connected networks. Summing the
//! outer products before subtracting them from a diagonal and dividing by
//! the pivot directly preserve the rounding order of EPANET's sparse solve.
use super::linear::LinearScratch;
use faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot;
use faer::sparse::SymbolicSparseColMat;
use faer::sparse::linalg::LltError;

struct Column {
    diag: u32,
    start: u32,
    end: u32,
    updates: u32,
}
struct Entry {
    row: u32,
    input: u32,
}

pub(super) struct ColumnPlan {
    columns: Vec<Column>,
    entries: Vec<Entry>,
    updates: Vec<(u32, u32)>,
}
impl ColumnPlan {
    pub fn new(
        pattern: &SymbolicSparseColMat<usize>,
        inverse: &[usize],
        columns: &[usize],
        rows: &[usize],
    ) -> Self {
        let n = inverse.len();
        let mut entries: Vec<_> = rows
            .iter()
            .map(|&r| Entry {
                row: r as u32,
                input: u32::MAX,
            })
            .collect();
        for (j, &pj) in inverse.iter().enumerate() {
            for p in pattern.col_ptr()[j]..pattern.col_ptr()[j + 1] {
                let pi = inverse[pattern.row_idx()[p]];
                let c = pi.min(pj);
                let r = pi.max(pj);
                let start = columns[c];
                let pos = rows[start..columns[c + 1]].binary_search(&r).unwrap();
                entries[start + pos].input = p as u32;
            }
        }
        // Each off-diagonal entry contributes to the column indexed by
        // its row. Schedule the visits once, in most-recent-first order.
        let mut pending = vec![Vec::<(usize, usize)>::new(); n];
        let mut updates = Vec::with_capacity(rows.len() - n);
        let mut plan = Vec::with_capacity(n);
        for j in 0..n {
            while let Some((p, end)) = pending[j].pop() {
                updates.push((p as u32, end as u32));
                if p + 1 < end {
                    pending[rows[p + 1]].push((p + 1, end));
                }
            }
            let start = columns[j] + 1;
            if start < columns[j + 1] {
                pending[rows[start]].push((start, columns[j + 1]));
            }
            plan.push(Column {
                diag: entries[start - 1].input,
                start: (start - 1) as u32,
                end: columns[j + 1] as u32,
                updates: updates.len() as u32,
            });
        }
        assert_eq!(updates.len(), rows.len() - n);
        Self {
            columns: plan,
            entries,
            updates,
        }
    }
    // Factor and entry indices share CSC offsets in these inner loops.
    #[allow(clippy::needless_range_loop)]
    pub fn solve(
        &self,
        values: &[f64],
        rhs: &mut [f64],
        perm: &[usize],
        scratch: &mut LinearScratch,
    ) -> Result<(), LltError> {
        let LinearScratch {
            factor, work, x, ..
        } = scratch;
        for (v, &i) in x.iter_mut().zip(perm) {
            *v = rhs[i];
        }
        let mut next = 0;
        for (j, c) in self.columns.iter().enumerate() {
            let mut sum = 0.;
            for &(pos, stop) in &self.updates[next..c.updates as usize] {
                let p = pos as usize;
                let a = factor[p];
                sum = a.mul_add(a, sum);
                for k in p + 1..stop as usize {
                    let r = self.entries[k].row as usize;
                    work[r] = factor[k].mul_add(a, work[r]);
                }
            }
            next = c.updates as usize;
            let d = values[c.diag as usize] - sum;
            if d <= 0. || d.is_nan() {
                work.fill(0.);
                return Err(NonPositivePivot { index: j + 1 }.into());
            }
            let pivot = d.sqrt();
            let start = c.start as usize;
            factor[start] = pivot;
            let y = x[j] / pivot;
            x[j] = y;
            for k in start + 1..c.end as usize {
                let e = &self.entries[k];
                let r = e.row as usize;
                let a = values.get(e.input as usize).copied().unwrap_or(0.);
                let l = (a - work[r]) / pivot;
                factor[k] = l;
                work[r] = 0.;
                x[r] = (-l).mul_add(y, x[r]);
            }
        }
        for (j, c) in self.columns.iter().enumerate().rev() {
            let col = c.start as usize;
            let mut b = x[j];
            for k in col + 1..c.end as usize {
                b = (-factor[k]).mul_add(x[self.entries[k].row as usize], b);
            }
            x[j] = b / factor[col];
            rhs[perm[j]] = x[j];
        }
        Ok(())
    }
}
