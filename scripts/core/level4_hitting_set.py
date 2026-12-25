"""
Level-4 (global critical set) augmentation via exact minimum hitting set.

Question: E* is proven Level-2* (family-relative critical set) but Level 3
(global uniqueness) fails. Can E* be augmented with a small number of extra
cells to reach a genuine Level-4 global critical set?

Method (exact, feasible for n=3,4 where the full set of Level-3 conflicts
is small enough to enumerate exhaustively):
  1. Use level3_check(..., collect_conflicts=True) to enumerate every Latin
     n-cube that agrees with E* but differs from the target L.
  2. Each conflict cube C gives a "diff set" = positions where C != L.
     Any single cell from that diff set (fixed to L's value) eliminates C.
  3. Compute the exact MINIMUM hitting set over all diff sets -> the
     smallest possible augmentation of E* that kills every conflict.
  4. Re-verify via level3_check that the augmented set has zero remaining
     conflicts (genuine Level 3), then check global minimality (no cell of
     the augmented set is removable while preserving Level 3) for Level 4.

Result (see scripts/run_exact_closure.py and paper Table 3(a) for the full
reproduction and writeup):
  n=3 (x=0 and x=1, all 8 pairs): augmentation is always exactly 1 cell.
  n=4 (x=0, all 576 pairs): augmentation is 2, 3, or 4 cells (mean 2.84).
  Every single case reaches genuine Level 4 (global critical set); E_star
  is preserved as a subset in all 584/584 cases (this never happens by
  restriction -- see level4_z3_greedy.py for the n=5 method, where
  unrestricted pruning does not preserve it in most sampled pairs).

Requires: phase4_verify.py (same directory).
"""
import sys
import os
import itertools

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase4_verify import (
    all_ls_with_fixed_row, all_ls_with_fixed_col, build_L,
    find_minimal_defining_set, embed_e2, embed_e3, build_E_star,
    level3_check,
)


def min_hitting_set(diff_sets):
    """Exact minimum hitting set via increasing cardinality search."""
    universe = sorted(set().union(*diff_sets)) if diff_sets else []
    for size in range(1, len(universe) + 1):
        for subset in itertools.combinations(universe, size):
            sset = set(subset)
            if all(sset & d for d in diff_sets):
                return sset
    return set(universe)


def augment_to_level3(L, E_star, n):
    """Return (E_star_augmented, added_positions, conflict_cubes)."""
    ok3, conflicts = level3_check(L, E_star, n, collect_conflicts=True)
    if ok3:
        return E_star, set(), []

    diff_sets = [
        frozenset(
            (a1, a2, a3)
            for a1 in range(n) for a2 in range(n) for a3 in range(n)
            if C[a1][a2][a3] != L[a1][a2][a3]
        )
        for C in conflicts
    ]
    hitting = min_hitting_set(diff_sets)
    added_cells = frozenset((a1, a2, a3, L[a1][a2][a3]) for (a1, a2, a3) in hitting)
    return frozenset(E_star) | added_cells, hitting, conflicts


def check_global_minimality(L, E, n):
    """Level 4: try removing each cell; if removal preserves global Level 3,
    the cell was redundant. Returns list of removable cells (empty = critical)."""
    E_list = list(E)
    removable = []
    for i, cell in enumerate(E_list):
        E_minus = frozenset(E_list[j] for j in range(len(E_list)) if j != i)
        ok, _ = level3_check(L, E_minus, n, collect_conflicts=False)
        if ok:
            removable.append(cell)
    return removable


def run_all_pairs(n, x, verbose=True):
    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    results = []
    for C2 in C2_class:
        for C3 in C3_class:
            L = build_L(C2, C3, n)
            D_C2 = find_minimal_defining_set(C2, C2_class)
            D_C3 = find_minimal_defining_set(C3, C3_class)
            E_star = build_E_star(embed_e2(D_C2, C2, n), embed_e3(D_C3, C3, x))

            E_aug, hitting, conflicts = augment_to_level3(L, E_star, n)
            ok3, remaining = level3_check(L, E_aug, n, collect_conflicts=True)
            removable = check_global_minimality(L, E_aug, n) if ok3 else None

            results.append({
                "|E*|": len(E_star), "n_conflicts": len(conflicts),
                "added": sorted(hitting), "|E**|": len(E_aug),
                "level3_ok": ok3, "level4_ok": ok3 and not removable,
            })
    if verbose:
        added_counts = [len(r["added"]) for r in results]
        l4 = sum(1 for r in results if r["level4_ok"])
        print(f"n={n}, x={x}: {len(results)} pairs. "
              f"Level 4 achieved: {l4}/{len(results)}. "
              f"Augmentation size: min={min(added_counts)}, max={max(added_counts)}, "
              f"mean={sum(added_counts)/len(added_counts):.2f}")
    return results


if __name__ == "__main__":
    run_all_pairs(n=3, x=0)
    run_all_pairs(n=3, x=1)
    run_all_pairs(n=4, x=0)