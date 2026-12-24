//! Minimum external degree ordering of junctions. EPANET 2.3 uses Liu's
//! GENMMD algorithm with delta = -1 (one elimination per degree update).
//! The order matters for components connected only by closed links: a
//! conductance of 1e-8 can be close to one ulp of the assembled diagonal.

/// The graph contains live vertices and eliminated elements. An element
/// represents the clique formed by eliminating its pivot, without storing
/// all the new edges individually.
pub(super) fn minimum_degree(n: usize, edges: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut adj = vec![Vec::new(); n];
    for (a, b) in edges {
        if a != b && !adj[a].contains(&b) {
            adj[a].push(b);
            adj[b].push(a);
        }
    }
    let mut buckets = vec![Vec::new(); n];
    let mut degree = vec![n; n];
    for (i, row) in adj.iter_mut().enumerate() {
        // EPANET inserts links at the front of each adjacency list.
        row.reverse();
        degree[i] = row.len();
        buckets[row.len()].push(i);
    }
    let mut parent: Vec<_> = (0..n).collect();
    let mut size = vec![1usize; n];
    let mut position = vec![n; n];
    let mut seen = vec![0usize; n];
    let mut stamp = 0;
    let mut min = 0;
    let mut count = 0;
    let mut reach = Vec::new();
    let mut elements = Vec::new();
    let mut pairs = Vec::new();
    let mut others = Vec::new();
    while count < n {
        // Old bucket entries become stale when a neighbor is eliminated.
        let pivot = loop {
            if let Some(i) = buckets[min].pop() {
                if degree[i] == min {
                    break i;
                }
            } else {
                min += 1;
            }
        };
        degree[pivot] = n;
        position[pivot] = count;
        if count + size[pivot] == n {
            break;
        }
        stamp += 1;
        seen[pivot] = stamp;
        reach.clear();
        elements.clear();
        for &v in &adj[pivot] {
            if size[v] == 0 || seen[v] == stamp {
                continue;
            }
            seen[v] = stamp;
            if position[v] == n {
                reach.push(v);
            } else {
                elements.push(v);
            }
        }
        for &e in elements.iter().rev() {
            for &v in &adj[e] {
                if size[v] != 0 && position[v] == n && seen[v] != stamp {
                    seen[v] = stamp;
                    reach.push(v);
                }
            }
            adj[e].clear();
        }
        pairs.clear();
        others.clear();
        let mut total = 0;
        for &v in &reach {
            degree[v] = n;
            adj[v].retain(|&u| size[u] != 0 && seen[u] != stamp);
            // Neighbors with no other connections can be numbered with
            // this pivot. Keep a parent chain for the final expansion.
            if adj[v].is_empty() {
                parent[v] = pivot;
                size[pivot] += size[v];
                size[v] = 0;
            } else {
                total += size[v];
                adj[v].push(pivot);
                if adj[v].len() == 2 {
                    pairs.push(v);
                } else {
                    others.push(v);
                }
            }
        }
        count += size[pivot];
        std::mem::swap(&mut adj[pivot], &mut reach);

        // Visit two-entry rows first. Rows shared by the same two
        // elements are indistinguishable and become one weighted vertex.
        let end = stamp + adj[pivot].len() + 1;
        for &v in &adj[pivot] {
            seen[v] = end;
        }
        for &v in pairs.iter().rev().chain(others.iter().rev()) {
            if size[v] == 0 || degree[v] != n {
                continue;
            }
            stamp += 1;
            let mut weight = total;
            let pair = adj[v].len() == 2;
            for &u in &adj[v] {
                if u == pivot || seen[u] >= stamp {
                    continue;
                }
                seen[u] = stamp;
                if position[u] == n {
                    weight += size[u];
                    continue;
                }
                for &w in &adj[u] {
                    if size[w] == 0 || w == v {
                        continue;
                    }
                    if seen[w] < stamp {
                        seen[w] = stamp;
                        weight += size[w];
                    } else if pair && degree[w] == n {
                        if adj[w].len() == 2 {
                            parent[w] = v;
                            size[v] += size[w];
                            size[w] = 0;
                        } else {
                            // Outmatched until the next adjacent elimination.
                            degree[w] = n + 1;
                        }
                    }
                }
            }
            let d = weight - size[v];
            degree[v] = d;
            buckets[d].push(v);
            min = min.min(d);
        }
        stamp = end;
    }
    // Expand supernodes in original junction order.
    let mut order = vec![0; n];
    for v in 0..n {
        if size[v] != 0 {
            order[position[v]] = v;
        }
    }
    for v in 0..n {
        if size[v] != 0 {
            continue;
        }
        let mut root = v;
        while root != parent[root] {
            root = parent[root];
        }
        parent[v] = root;
        position[root] += 1;
        order[position[root]] = v;
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn epanet_order_with_parallel_pipes_and_an_isolated_junction() {
        // Two cycles share an edge. Junction 7 connects only to a reservoir.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (1, 4),
            (4, 5),
            (5, 6),
            (6, 2),
            (1, 0),
        ];
        assert_eq!(
            minimum_degree(8, edges.into_iter()),
            [7, 6, 5, 4, 1, 0, 2, 3]
        );
    }
}
