"""
100-target n=5 structure-free full-array baseline: F_5(0), seed 7 (Table 3(b)).

Greedy-prunes the full 125-cell array to a global critical set using Z3 under
natural, reverse, and two seeded random removal orders. For seed 7, the 100
sampled targets are a strict prefix of run_n5_dual_1000.py (verified by
generate_n5_baseline_manifest.py).

Requires: z3-solver==4.16.0
Runtime: ~1.2 h locally (Apple M-series).
Writes data/baselines/n5_baseline_sample_100.json.
"""
import sys, os, json, time
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(SCRIPTS_DIR, "core"))
DATA_OUT = os.path.join(os.path.dirname(SCRIPTS_DIR), "data", "baselines")
from baseline_from_scratch_n5 import run_sample

if __name__ == "__main__":
    n, x, sample_size, seed, n_random_orders = 5, 0, 100, 7, 2
    t0 = time.time()
    results = run_sample(n=n, x=x, sample_size=sample_size, seed=seed,
                         n_random_orders=n_random_orders)
    doc = {
        "n": n, "x": x, "sample_size": sample_size, "seed": seed,
        "n_random_orders": n_random_orders,
        "wall_seconds": round(time.time() - t0, 1),
        "results": results,
    }
    os.makedirs(DATA_OUT, exist_ok=True)
    out_path = os.path.join(DATA_OUT, "n5_baseline_sample_100.json")
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)
    print(f"\nSaved raw results to {out_path} ({round(time.time()-t0)}s)")
