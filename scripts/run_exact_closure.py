"""
Regenerates the exact minimum-hitting-set closure JSONs for n=3 (x=0,1)
and n=4 (x=0), used by Table 3(a) in the JIP paper.

Calls run_all_pairs() from core/level4_hitting_set.py and writes compact
records to data/exact_closure/.

Usage:
    python3 scripts/run_exact_closure.py
"""
import json
import os
import sys

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(SCRIPTS_DIR, "core"))
DATA_OUT = os.path.join(os.path.dirname(SCRIPTS_DIR), "data", "exact_closure")

from level4_hitting_set import run_all_pairs


def _compact(results):
    return [
        {
            "E_star_size": r["|E*|"],
            "n_conflicts": r["n_conflicts"],
            "added_size": len(r["added"]),
            "E_aug_size": r["|E**|"],
            "level3_ok": r["level3_ok"],
            "level4_ok": r["level4_ok"],
        }
        for r in results
    ]


def generate(n, x, verbose=True):
    results = run_all_pairs(n=n, x=x, verbose=verbose)
    compact = _compact(results)
    os.makedirs(DATA_OUT, exist_ok=True)
    out_path = os.path.join(DATA_OUT, f"n{n}_x{x}_exact_closure.json")
    with open(out_path, "w") as f:
        json.dump(compact, f, indent=2)
    print(f"Saved {len(compact)} records to {out_path}")
    return compact


if __name__ == "__main__":
    generate(n=3, x=0)
    generate(n=3, x=1)
    generate(n=4, x=0)
