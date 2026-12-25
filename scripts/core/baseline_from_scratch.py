"""
Baseline: build a global critical set (Level 4) for a target Latin cube L
by greedy pruning starting from the FULL array, with no family-structure
seed at all -- i.e. what a "family-oblivious" decoder with no side
information would have to do from scratch.

Purpose: test whether E*-seeded closure (level4_hitting_set.py,
level4_z3_greedy.py) actually benefits from family side-information, by
comparing final critical-set sizes against this structure-free baseline.
Pruning order affects the final (non-unique) inclusion-minimal set reached,
so multiple orders are tried per pair: natural (row-major) order, reversed
order, and several random orders (seeded, for reproducibility).

Requires: phase4_verify.py (same directory), stdlib only for n=3,4.

Usage: python3 baseline_from_scratch.py
Runtime: under 1s. Writes n3_baseline_sample.json (both anchors, x=0
and x=1 -- both are needed to reproduce the checked-in file; running
run_all_pairs() for a single anchor only reproduces half of it).
"""
import sys
import os
import random
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase4_verify import (
    all_ls_with_fixed_row, all_ls_with_fixed_col, build_L, level3_check,
)


def full_array(L, n):
    return frozenset(
        (a1, a2, a3, L[a1][a2][a3])
        for a1 in range(n) for a2 in range(n) for a3 in range(n)
    )


def greedy_prune(L, E, n, order_cells):
    """Iterative greedy pruning: try removing each cell (in the given
    order) from the CURRENT (shrinking) set; keep the removal if the
    result is still Level 3. Mirrors minimize_level3()'s logic exactly,
    but against the exhaustive level3_check() oracle instead of Z3."""
    E = set(E)
    for cell in order_cells:
        if cell not in E:
            continue
        E_minus = frozenset(E - {cell})
        ok, _ = level3_check(L, E_minus, n, collect_conflicts=False)
        if ok:
            E = E_minus
    return frozenset(E)


def run_pair(C2, C3, n, x, n_random_orders=2, seed=0):
    L = build_L(C2, C3, n)
    E_full = full_array(L, n)
    cells = sorted((a1, a2, a3, v) for (a1, a2, a3, v) in E_full)
    rng = random.Random(seed)

    results = {}
    t0 = time.time()
    results["natural"] = len(greedy_prune(L, E_full, n, cells))
    results["reverse"] = len(greedy_prune(L, E_full, n, list(reversed(cells))))
    random_sizes = []
    for i in range(n_random_orders):
        order = cells[:]
        rng.shuffle(order)
        random_sizes.append(len(greedy_prune(L, E_full, n, order)))
    results["random"] = random_sizes
    results["time_s"] = time.time() - t0
    return results


def run_all_pairs(n, x, n_random_orders=2, seed=0, verbose=True):
    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    out = []
    t_start = time.time()
    for idx, (C2, C3) in enumerate(
        (c2, c3) for c2 in C2_class for c3 in C3_class
    ):
        r = run_pair(C2, C3, n, x, n_random_orders=n_random_orders, seed=seed + idx)
        out.append(r)
        if verbose:
            all_sizes = [r["natural"], r["reverse"], *r["random"]]
            print(f"[{idx+1}] natural={r['natural']} reverse={r['reverse']} "
                  f"random={r['random']} range=[{min(all_sizes)},{max(all_sizes)}] "
                  f"time={r['time_s']:.2f}s")
    if verbose:
        all_min = [min(r["natural"], r["reverse"], *r["random"]) for r in out]
        all_max = [max(r["natural"], r["reverse"], *r["random"]) for r in out]
        print(f"\nn={n}, x={x}: {len(out)} pairs, {time.time()-t_start:.1f}s total")
        print(f"  per-pair min range: [{min(all_min)},{max(all_min)}]  mean min={sum(all_min)/len(all_min):.2f}")
        print(f"  per-pair max range: [{min(all_max)},{max(all_max)}]  mean max={sum(all_max)/len(all_max):.2f}")
    return out


if __name__ == "__main__":
    import json

    out0 = run_all_pairs(n=3, x=0)
    out1 = run_all_pairs(n=3, x=1)
    doc = {
        "n": 3,
        "description": (
            "exhaustive n=3 structure-free baseline, 4 pairs each for "
            "x=0 and x=1 (8 total), natural/reverse/best-of-4 (two "
            "random orders)"
        ),
        "x0": out0,
        "x1": out1,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "n3_baseline_sample.json")
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)
    print(f"\nSaved raw results to n3_baseline_sample.json")
