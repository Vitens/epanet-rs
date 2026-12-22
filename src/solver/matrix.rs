//! Sparsity pattern, CSC indexing and AMD ordering helpers for the Jacobian matrix.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::sparse::SymbolicSparseColMat;
use faer::sparse::linalg::amd;

use crate::model::network::Network;
use crate::model::node::NodeType;

pub struct ResistanceCoefficients {
    pub g_inv: Vec<f64>,
    pub y: Vec<f64>,
}

impl ResistanceCoefficients {
    pub fn new(size: usize) -> Self {
        Self {
            g_inv: vec![0.0; size],
            y: vec![0.0; size],
        }
    }
}

/// CSC (Compressed Sparse Column) indices for the Jacobian matrix used in the Global Gradient Algorithm
#[derive(Default)]
pub struct CSCIndex {
    pub diag_u: Option<usize>,   // CSC index for J[u,u]
    pub diag_v: Option<usize>,   // CSC index for J[v,v]
    pub off_diag: Option<usize>, // CSC index for lower triangular off-diagonal entry
}

/// Helper function to find the CSC index for a given row and column
#[inline]
pub fn find_csc_index(
    sym: faer::sparse::SymbolicSparseColMatRef<usize>,
    row: usize,
    col: usize,
) -> Option<usize> {
    let col_start = sym.col_ptr()[col];
    let col_end = sym.col_ptr()[col + 1];
    sym.row_idx()[col_start..col_end]
        .iter()
        .position(|&r| r == row)
        .map(|pos| col_start + pos)
}

/// Build sparsity pattern
pub fn build_sparsity_pattern(
    network: &Network,
    node_to_unknown: &[Option<usize>],
) -> SymbolicSparseColMat<usize> {
    let n_unknowns = node_to_unknown.iter().filter(|&x| x.is_some()).count();

    let edges = network.links.iter().filter_map(|link| {
        let u = node_to_unknown[link.start_node]?;
        let v = node_to_unknown[link.end_node]?;
        (u != v).then_some((u.min(v), u.max(v)))
    });
    lower_pattern(n_unknowns, edges)
}

pub(super) fn lower_pattern(
    n_unknowns: usize,
    edges: impl Iterator<Item = (usize, usize)> + Clone,
) -> SymbolicSparseColMat<usize> {
    // Count lower-triangular entries per column. Every unknown has a
    // diagonal, even an isolated junction that may need to be grounded.
    let mut next = vec![1; n_unknowns];
    for (col, _) in edges.clone() {
        next[col] += 1;
    }
    let mut nnz = 0;
    for count in &mut next {
        let start = nnz;
        nnz += *count;
        *count = start;
    }
    let mut rows = vec![0; nnz];
    for (col, pos) in next.iter_mut().enumerate() {
        rows[*pos] = col;
        *pos += 1;
    }
    for (col, row) in edges {
        rows[next[col]] = row;
        next[col] += 1;
    }

    // Sort only within each column and coalesce parallel links in place.
    let mut col_ptr = Vec::with_capacity(n_unknowns + 1);
    let mut start = 0;
    let mut write = 0;
    for end in next {
        col_ptr.push(write);
        rows[start + 1..end].sort_unstable();
        for read in start..end {
            if read == start || rows[read] != rows[write - 1] {
                rows[write] = rows[read];
                write += 1;
            }
        }
        start = end;
    }
    col_ptr.push(write);
    rows.truncate(write);
    SymbolicSparseColMat::new_checked(n_unknowns, n_unknowns, col_ptr, None, rows)
}

/// Build global unknown-numbering map
pub fn build_unknown_numbering_map(network: &Network) -> Vec<Option<usize>> {
    let mut unknown_id = 0;
    let node_to_unknown: Vec<Option<usize>> = network
        .nodes
        .iter()
        .map(|n| {
            if matches!(n.node_type, NodeType::Junction { .. }) && !n.disabled {
                let id = unknown_id;
                unknown_id += 1;
                Some(id)
            } else {
                None
            }
        })
        .collect();
    node_to_unknown
}

/// Map each link to its CSC (Compressed Sparse Column) indices
pub fn map_links_to_csc_indices(
    network: &Network,
    sparsity_pattern: &SymbolicSparseColMat<usize>,
    node_to_unknown: &[Option<usize>],
) -> Vec<CSCIndex> {
    let mut csc_indices = Vec::with_capacity(network.links.len());
    for link in network.links.iter() {
        let mut csc_index = CSCIndex::default();
        let u = node_to_unknown[link.start_node];
        let v = node_to_unknown[link.end_node];

        let sym = sparsity_pattern.as_ref();
        if let Some(i) = u {
            csc_index.diag_u = find_csc_index(sym, i, i);
        }
        if let Some(j) = v {
            csc_index.diag_v = find_csc_index(sym, j, j);
        }
        if let (Some(i), Some(j)) = (u, v) {
            let (row, col) = if i >= j { (i, j) } else { (j, i) };
            csc_index.off_diag = find_csc_index(sym, row, col);
        }
        csc_indices.push(csc_index);
    }
    csc_indices
}

/// Map each node to its row in the Jacobian matrix
pub fn map_nodes_to_rows(
    network: &Network,
    sparsity_pattern: &SymbolicSparseColMat<usize>,
    node_to_unknown: &[Option<usize>],
) -> Vec<Option<usize>> {
    let mut node_rows = Vec::with_capacity(network.nodes.len());

    for (i, _) in network.nodes.iter().enumerate() {
        if let Some(idx) = node_to_unknown[i] {
            let row = find_csc_index(sparsity_pattern.as_ref(), idx, idx).unwrap();
            node_rows.push(Some(row));
        } else {
            node_rows.push(None);
        }
    }
    node_rows
}

/// Compute AMD fill-reducing permutation
/// Returns the forward permutation, used to map LLT errors back to the original unknowns
pub fn compute_amd_permutation(
    sparsity_pattern: &SymbolicSparseColMat<usize>,
    node_to_unknown: &[Option<usize>],
) -> Vec<usize> {
    let n_unknowns = node_to_unknown.iter().filter(|x| x.is_some()).count();
    let a_nnz = sparsity_pattern.as_ref().compute_nnz();
    let mut perm_fwd = vec![0usize; n_unknowns];
    let mut perm_inv = vec![0usize; n_unknowns];
    {
        let scratch_size = amd::order_maybe_unsorted_scratch::<usize>(n_unknowns, a_nnz);
        let mut mem = MemBuffer::new(scratch_size);
        amd::order_maybe_unsorted(
            &mut perm_fwd,
            &mut perm_inv,
            sparsity_pattern.as_ref(),
            amd::Control::default(),
            MemStack::new(&mut mem),
        )
        .expect("Failed to compute AMD ordering");
    }

    perm_fwd
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_links_share_a_slot_and_isolated_unknowns_keep_their_diagonal() {
        let edges = [(0, 3), (0, 2), (1, 3), (0, 2), (1, 3), (0, 3)];
        let pattern = lower_pattern(5, edges.into_iter());
        assert_eq!(pattern.col_ptr(), &[0, 3, 5, 6, 7, 8]);
        assert_eq!(pattern.row_idx(), &[0, 2, 3, 1, 3, 2, 3, 4]);
    }
}
