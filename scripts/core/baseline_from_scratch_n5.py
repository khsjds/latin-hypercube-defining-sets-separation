"""
n=5 counterpart of baseline_from_scratch.py: greedy-prune the FULL array
down to a global critical set with no family-structure seed, using the
same SMT (Z3) oracle as level4_z3_greedy.py instead of exhaustive
backtracking (infeasible at n=5). Reuses minimize_level3() directly --
it already takes an ordered iterable of (a1,a2,a3,v) cells and removes
them in that order, which is exactly what's needed to test natural vs.
reverse vs. random removal order.

Requires: pip install z3-solver

Usage: invoked by scripts/run_baseline_n5_100.py (100-target sample, seed 7)
for Table 3(b).
"""
import sys
import os
import random
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase4_verify import (
    all_ls_with_fixed_row, all_ls_with_fixed_col, build_L,
    find_defining_set_fast,
)
from level4_z3_greedy import minimize_level3


def full_array_cells(L, n):
    return [
        (a1, a2, a3, L[a1][a2][a3])
        for a1 in range(n) for a2 in range(n) for a3 in range(n)
    ]


def run_pair(C2, C3, n, x, n_random_orders=2, seed=0):
    L = build_L(C2, C3, n)
    cells = full_array_cells(L, n)
    rng = random.Random(seed)

    results = {}
    t0 = time.time()
    E_nat, _, _, _ = minimize_level3(L, cells, n, protect=None)
    results["natural"] = len(E_nat)
    E_rev, _, _, _ = minimize_level3(L, list(reversed(cells)), n, protect=None)
    results["reverse"] = len(E_rev)
    random_sizes = []
    for i in range(n_random_orders):
        order = cells[:]
        rng.shuffle(order)
        E_rand, _, _, _ = minimize_level3(L, order, n, protect=None)
        random_sizes.append(len(E_rand))
    results["random"] = random_sizes
    results["time_s"] = time.time() - t0
    return results


def run_sample(n=5, x=0, sample_size=15, seed=7, n_random_orders=2, verbose=True):
    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    rng = random.Random(seed)
    all_pairs = [(C2, C3) for C2 in C2_class for C3 in C3_class]
    sample = rng.sample(all_pairs, sample_size)

    out = []
    t_start = time.time()
    for idx, (C2, C3) in enumerate(sample):
        r = run_pair(C2, C3, n, x, n_random_orders=n_random_orders, seed=seed + idx)
        out.append(r)
        if verbose:
            all_sizes = [r["natural"], r["reverse"], *r["random"]]
            print(f"[{idx+1}/{sample_size}] natural={r['natural']} "
                  f"reverse={r['reverse']} random={r['random']} "
                  f"range=[{min(all_sizes)},{max(all_sizes)}] "
                  f"time={r['time_s']:.1f}s "
                  f"(elapsed_total={time.time()-t_start:.0f}s)")
    if verbose and out:
        all_min = [min(r["natural"], r["reverse"], *r["random"]) for r in out]
        print(f"\nn={n}: {len(out)}/{sample_size} pairs, {time.time()-t_start:.1f}s total")
        print(f"  per-pair min: range=[{min(all_min)},{max(all_min)}] mean={sum(all_min)/len(all_min):.2f}")
    return out


if __name__ == "__main__":
    import json

    n, x, sample_size, seed, n_random_orders = 5, 0, 20, 7, 2
    results = run_sample(n=n, x=x, sample_size=sample_size, seed=seed,
                          n_random_orders=n_random_orders)
    doc = {
        "n": n, "x": x, "sample_size": sample_size, "seed": seed,
        "n_random_orders": n_random_orders, "results": results,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "n5_baseline_sample.json")
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)
    print(f"\nSaved raw results to n5_baseline_sample.json")
