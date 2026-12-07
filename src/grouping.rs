//! The pairwise union-find grouping shared by [`crate::collinear`] and
//! [`crate::concentric`].

/// Groups `0..n` by pairwise joins: every pair for which `joins` is true is
/// unioned, then the members are collected per root.
///
/// Only groups of two or more come back, ordered by their first member;
/// each group's members are ascending.
pub(crate) fn group_by_join(
    n: usize,
    mut joins: impl FnMut(usize, usize) -> bool,
) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        for j in (i + 1)..n {
            if joins(i, j) {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                if a != b {
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
    }

    let mut by_root: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        let r = root(&mut parent, i);
        by_root[r].push(i);
    }
    by_root
        .into_iter()
        .filter(|members| members.len() >= 2)
        .collect()
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chains_group_by_their_lowest_member_and_singletons_are_dropped() {
        // 0-4 and 2-3 are chains; 1 is alone; 5-6 is a pair.
        let edges = [(2, 3), (4, 0), (6, 5), (3, 2)];
        let groups = group_by_join(7, |i, j| edges.contains(&(i, j)) || edges.contains(&(j, i)));
        assert_eq!(groups, vec![vec![0, 4], vec![2, 3], vec![5, 6]]);
    }

    #[test]
    fn no_joins_or_fewer_than_two_items_give_no_groups() {
        assert!(group_by_join(0, |_, _| true).is_empty());
        assert!(group_by_join(1, |_, _| true).is_empty());
        assert!(group_by_join(5, |_, _| false).is_empty());
    }

    #[test]
    fn every_pair_is_asked_once_in_ascending_order() {
        let mut pairs = Vec::new();
        group_by_join(4, |i, j| {
            pairs.push((i, j));
            false
        });
        assert_eq!(pairs, vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]);
    }
}
