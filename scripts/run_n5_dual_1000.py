"""
1,000-pair n=5 SMT closure sample: F_5(0), seed=7, dual pruning modes (Table 3(a)).

Uses Algorithm 1 (core/level4_z3_greedy.py:run_sample_dual) with Z3 v4.16.0.
For seed 7, the first 100 sampled targets are paired with run_baseline_n5_100.py
(Table 3(b)).

Runtime: ~2.5-3 h locally (Apple M-series). Verify the output with:
    python3 scripts/verify_n5_dual.py release_assets/n5_dual_pruning_sample_1000.json.gz --witness-only
    python3 scripts/verify_n5_dual.py release_assets/n5_dual_pruning_sample_1000.json.gz --full
"""
import sys, os
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(SCRIPTS_DIR, "core"))
RELEASE_DIR = os.path.join(os.path.dirname(SCRIPTS_DIR), "release_assets")
from level4_z3_greedy import run_sample_dual

if __name__ == "__main__":
    results = run_sample_dual(n=5, x=0, sample_size=1000, seed=7, verbose=True)

    import json
    import platform
    import z3

    os.makedirs(RELEASE_DIR, exist_ok=True)
    out_path = os.path.join(RELEASE_DIR, "n5_dual_pruning_sample_1000.json")
    with open(out_path, "w") as f:
        json.dump({
            "schema_version": 2,
            "description": (
                "n=5, x=0, 1000-pair random sample (seed=7), dual pruning "
                "modes (Table 3(a)); re-checkable by verify_n5_dual.py and "
                "run_proofcheck_n5.py."
            ),
            "python_version": platform.python_version(),
            "z3_version": z3.get_version_string(),
            "n": 5,
            "x": 0,
            "seed": 7,
            "sample_size": 1000,
            "results": results,
        }, f, indent=2)
    print(f"\nSaved raw results to {out_path}")
