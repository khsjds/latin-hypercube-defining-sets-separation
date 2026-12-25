"""Structure-free n=4 full-array greedy baseline on all 576 anchored pairs (x=0), Table 3(b).

Convention: pair idx in the full product enumeration; two random removal orders
seeded with idx, plus natural and reverse lexicographic orders.
"""
import sys, os, json, time
from multiprocessing import Pool
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(SCRIPTS_DIR, "core"))
DATA_OUT = os.path.join(os.path.dirname(SCRIPTS_DIR), "data", "baselines")
from phase4_verify import all_ls_with_fixed_row, all_ls_with_fixed_col
from baseline_from_scratch import run_pair
n, x = 4, 0
C2s = all_ls_with_fixed_row(n, x); C3s = all_ls_with_fixed_col(n, col=0)
pairs = [(a, b) for a in C2s for b in C3s]
def work(idx):
    C2, C3 = pairs[idx]
    r = run_pair(C2, C3, n, x, n_random_orders=2, seed=idx); r["idx"] = idx; return r
if __name__ == "__main__":
    t = time.time()
    with Pool(12) as p:
        res = []
        for i, r in enumerate(p.imap_unordered(work, range(len(pairs)))):
            res.append(r)
            if (i + 1) % 24 == 0: print(f"{i+1}/576 {time.time()-t:.0f}s", flush=True)
    res.sort(key=lambda r: r["idx"])
    os.makedirs(DATA_OUT, exist_ok=True)
    out = os.path.join(DATA_OUT, "n4_baseline_all576.json")
    json.dump({"n": n, "x": x, "n_random_orders": 2, "seed_convention": "pair index", "wall_seconds": time.time()-t, "results": res}, open(out, "w"), indent=1)
    print("saved", out)
