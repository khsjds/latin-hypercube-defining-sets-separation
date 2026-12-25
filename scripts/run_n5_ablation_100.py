"""Matched 100-target n=5 ablation separating:
  (1) Alg. 1 from family-aware seed E* (single unrestricted pass),
  (2) Alg. 1 from equal-size random seed (same |E*|, single unrestricted pass),
  (3) Alg. 1 from empty set (single unrestricted pass),
  (4) Single full-array random-order pruning pass (Random A order).

Reuses the exact 100 matched targets from data/baselines/n5_baseline_100_manifest.json
(verified by target SHA-256), using the exact Z3 v4.16.0 oracle from
scripts/core/level4_z3_greedy.py, and records separate seed, augment, prune,
and total wall-clock times plus exact query counts.

Usage:
    python3 -u scripts/run_n5_ablation_100.py [--start 0] [--end 100] [--out PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import platform
import random
import statistics
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE / "core"))

from phase4_verify import (
    all_ls_with_fixed_row,
    all_ls_with_fixed_col,
    build_L,
    find_defining_set_fast,
    embed_e2,
    embed_e3,
    build_E_star,
)
from level4_z3_greedy import (
    build_base_constraints,
    check_unique,
    greedy_augment_to_level3,
    minimize_level3,
)


def cube_hash(L) -> str:
    return hashlib.sha256(json.dumps(L, separators=(",", ":")).encode()).hexdigest()


def run_alg1_single_pass(target, init_E, n: int, diff_rng_seed: int | None = None) -> dict:
    """Run Algorithm 1 (augment + single unrestricted pruning pass) with exact counts and timings.

    If diff_rng_seed is None, selects the lex-first differing cell (matching level4_z3_greedy.py).
    Otherwise selects a uniformly random differing cell from each conflict cube.
    """
    t_aug0 = time.time()
    if diff_rng_seed is None:
        E_final, added, rounds, _, _ = greedy_augment_to_level3(target, init_E, n)
        assert E_final is not None
        aug_queries = rounds
    else:
        L_vars, base = build_base_constraints(n)
        E_dict = {(a1, a2, a3): v for (a1, a2, a3, v) in init_E}
        rng = random.Random(diff_rng_seed)
        added = []
        aug_queries = 0
        while True:
            aug_queries += 1
            unique, conflict = check_unique(target, E_dict, n, L_vars, base)
            assert unique is not None
            if unique:
                break
            diffs = [
                (a1, a2, a3)
                for a1 in range(n) for a2 in range(n) for a3 in range(n)
                if conflict[a1][a2][a3] != target[a1][a2][a3]
            ]
            c = rng.choice(diffs)
            v = target[c[0]][c[1]][c[2]]
            E_dict[c] = v
            added.append((*c, v))
        E_final = frozenset(init_E) | frozenset(added)
    t_aug1 = time.time()

    t_pr0 = time.time()
    E_min, removed, witnesses, _ = minimize_level3(target, E_final, n, protect=None)
    t_pr1 = time.time()
    prune_queries = len(E_final)

    assert len(witnesses) == len(E_min)
    return {
        "init_size": len(init_E),
        "added": len(added),
        "final_size": len(E_min),
        "queries": aug_queries + prune_queries,
        "aug_queries": aug_queries,
        "prune_queries": prune_queries,
        "augment_s": round(t_aug1 - t_aug0, 4),
        "prune_s": round(t_pr1 - t_pr0, 4),
        "total_s": round((t_aug1 - t_aug0) + (t_pr1 - t_pr0), 4),
    }


def run_single_full_random(target, n: int, rng_seed: int) -> dict:
    """Run one full-array random-order pruning pass (Random A order, seed = 7 + idx)."""
    cells = [
        (a1, a2, a3, target[a1][a2][a3])
        for a1 in range(n) for a2 in range(n) for a3 in range(n)
    ]
    rng = random.Random(rng_seed)
    order = cells[:]
    rng.shuffle(order)

    t0 = time.time()
    E_min, _, witnesses, _ = minimize_level3(target, order, n, protect=None)
    t1 = time.time()
    assert len(witnesses) == len(E_min)
    return {
        "final_size": len(E_min),
        "queries": n ** 3,
        "total_s": round(t1 - t0, 4),
    }


_WORKER_C2S = None
_WORKER_C3S = None
_WORKER_ALL_COORDS = None


def _init_worker(n: int, x: int) -> None:
    global _WORKER_C2S, _WORKER_C3S, _WORKER_ALL_COORDS
    _WORKER_C2S = all_ls_with_fixed_row(n, x)
    _WORKER_C3S = all_ls_with_fixed_col(n, 0)
    _WORKER_ALL_COORDS = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)]


def _process_one(task: tuple[int, dict]) -> dict:
    idx, ent = task
    n, x = 5, 0
    C2, C3 = _WORKER_C2S[ent["C2_index"]], _WORKER_C3S[ent["C3_index"]]
    L = build_L(C2, C3, n)
    assert cube_hash(L) == ent["target_sha256"]

    ts0 = time.time()
    D2 = find_defining_set_fast(C2, _WORKER_C2S)
    D3 = find_defining_set_fast(C3, _WORKER_C3S)
    E_star = build_E_star(embed_e2(D2, C2, n), embed_e3(D3, C3, x))
    ts1 = time.time()
    assert len(E_star) == ent["e_star_size"]

    rng_rs = random.Random(1000 + idx)
    rand_coords = rng_rs.sample(_WORKER_ALL_COORDS, len(E_star))
    E_rand = frozenset((a, b, c, L[a][b][c]) for (a, b, c) in rand_coords)

    r_seed = run_alg1_single_pass(L, E_star, n)
    r_seed["seed_s"] = round(ts1 - ts0, 4)
    r_rand = run_alg1_single_pass(L, E_rand, n)
    r_empty = run_alg1_single_pass(L, frozenset(), n, diff_rng_seed=2000 + idx)
    r_fullA = run_single_full_random(L, n, rng_seed=7 + idx)
    assert r_fullA["final_size"] == ent["baseline_random"][0]

    return {
        "row_index": ent["row_index"],
        "C2_index": ent["C2_index"],
        "C3_index": ent["C3_index"],
        "target_sha256": ent["target_sha256"],
        "alg1_seeded": r_seed,
        "alg1_random_same_size": r_rand,
        "alg1_empty_randdiff": r_empty,
        "full_random_A": r_fullA,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", type=int, default=0, help="Start target index inclusive (default 0).")
    parser.add_argument("--end", type=int, default=100, help="End target index exclusive (default 100).")
    parser.add_argument(
        "--out",
        default=str(REPO / "data" / "ablations" / "n5_ablation_100.json"),
    )
    args = parser.parse_args()

    manifest = json.loads((REPO / "data" / "baselines" / "n5_baseline_100_manifest.json").read_text())
    entries = manifest["entries"][args.start : args.end]
    n, x = 5, 0
    _init_worker(n, x)

    t_wall0 = time.time()
    records = []
    for rel_i, ent in enumerate(entries):
        idx = args.start + rel_i
        rec = _process_one((idx, ent))
        records.append(rec)
        print(
            f"[{rel_i+1}/{len(entries)} | idx={idx}] "
            f"seed={rec['alg1_seeded']['final_size']}({rec['alg1_seeded']['queries']}q,{rec['alg1_seeded']['total_s']:.1f}s) "
            f"rand={rec['alg1_random_same_size']['final_size']}({rec['alg1_random_same_size']['queries']}q,{rec['alg1_random_same_size']['total_s']:.1f}s) "
            f"empty={rec['alg1_empty_randdiff']['final_size']}({rec['alg1_empty_randdiff']['queries']}q,{rec['alg1_empty_randdiff']['total_s']:.1f}s) "
            f"fullA={rec['full_random_A']['final_size']}(125q,{rec['full_random_A']['total_s']:.1f}s) "
            f"elapsed={time.time()-t_wall0:.0f}s",
            flush=True,
        )

    def agg(key):
        out = {
            "mean_size": round(statistics.mean(r[key]["final_size"] for r in records), 4),
            "mean_queries": round(statistics.mean(r[key]["queries"] for r in records), 4),
            "mean_total_s": round(statistics.mean(r[key]["total_s"] for r in records), 4),
        }
        if "augment_s" in records[0][key]:
            out["mean_augment_s"] = round(statistics.mean(r[key]["augment_s"] for r in records), 4)
            out["mean_prune_s"] = round(statistics.mean(r[key]["prune_s"] for r in records), 4)
        if "seed_s" in records[0][key]:
            out["mean_seed_s"] = round(statistics.mean(r[key]["seed_s"] for r in records), 4)
        return out

    summary = {
        "n": 5,
        "k": 3,
        "x": 0,
        "range": [args.start, args.end],
        "targets": len(records),
        "platform": platform.platform(),
        "alg1_seeded": agg("alg1_seeded"),
        "alg1_random_same_size": agg("alg1_random_same_size"),
        "alg1_empty_randdiff": agg("alg1_empty_randdiff"),
        "full_random_A": agg("full_random_A"),
        "elapsed_s": round(time.time() - t_wall0, 2),
    }

    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"summary": summary, "records": records}, indent=1))
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("Wrote:", out_path)


if __name__ == "__main__":
    main()
