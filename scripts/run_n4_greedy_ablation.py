"""Exact deterministic Algorithm 1 ablation on all 576 targets in F_4(0),
plus exact family-aware minimum d_F(L) and Table 1 E* U O check.

Compares Algorithm 1 (unrestricted pruning, lex-first conflict cube, lex-first
differing cell, lex-order pruning) from three starting sets:
  - family-aware seed E* (same canonical seeds as run_exact_closure.py),
  - equal-size random seed (same |E*|, shared RNG seed 7),
  - empty set.

Also checks:
  - exact d_F(L) over all 64 cells for every L in F_4(0),
  - exact global completion count of E* U O for the cyclic cube (Example 1).

Writes data/ablations/n4_greedy_ablation_576.json (or --out PATH).
Standard library only; runs in ~15 seconds.

Usage:
    python3 scripts/run_n4_greedy_ablation.py [--out PATH]
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import pathlib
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
    find_minimal_defining_set,
    embed_e2,
    embed_e3,
    build_E_star,
)


def enumerate_all_order4_cubes() -> list[bytes]:
    """Enumerate all 55,296 Latin 3-cubes of order 4 as 64-byte flat tuples."""
    # Generate all 576 Latin squares of order 4
    squares = []
    perms = list(itertools.permutations(range(4)))
    for r0 in perms:
        for r1 in perms:
            if any(a == b for a, b in zip(r0, r1)):
                continue
            for r2 in perms:
                if any(a == c or b == c for a, b, c in zip(r0, r1, r2)):
                    continue
                r3 = tuple(6 - a - b - c for a, b, c in zip(r0, r1, r2))
                if len(set(r3)) == 4:
                    squares.append((r0, r1, r2, r3))
    assert len(squares) == 576
    # Flatten each square to 16 ints
    sq_flat = [tuple(x for row in s for x in row) for s in squares]
    # Compatible pairs of disjoint layers
    compat = [[] for _ in range(576)]
    for i in range(576):
        si = sq_flat[i]
        for j in range(576):
            sj = sq_flat[j]
            if all(a != b for a, b in zip(si, sj)):
                compat[i].append(j)
    # Build 4-layer cubes
    sq_map = {s: idx for idx, s in enumerate(sq_flat)}
    cubes = []
    for i in range(576):
        si = sq_flat[i]
        ci = set(compat[i])
        for j in compat[i]:
            sj = sq_flat[j]
            for k in compat[j]:
                if k not in ci:
                    continue
                sk = sq_flat[k]
                s3 = tuple(6 - a - b - c for a, b, c in zip(si, sj, sk))
                if s3 in sq_map:
                    cubes.append(bytes(si + sj + sk + s3))
    assert len(cubes) == 55296
    cubes.sort()  # canonical lexicographic order
    return cubes


def build_position_bitmasks(cubes: list[bytes]) -> list[list[int]]:
    """masks[pos][val] = bitmask of cube indices having cube[pos] == val."""
    masks = [[0, 0, 0, 0] for _ in range(64)]
    for idx, c in enumerate(cubes):
        bit = 1 << idx
        for pos, val in enumerate(c):
            masks[pos][val] |= bit
    return masks


def run_alg1_exact(
    target_idx: int,
    target: bytes,
    init_cells: list[int],
    cubes: list[bytes],
    masks: list[list[int]],
) -> dict:
    """Deterministic Algorithm 1 with exact oracle over all 55,296 cubes."""
    all_mask = (1 << len(cubes)) - 1
    target_bit = 1 << target_idx

    def conflict_oracle(cell_set: list[int]) -> tuple[int | None, int]:
        m = all_mask
        for p in cell_set:
            m &= masks[p][target[p]]
            if m == target_bit:
                return None, 1
        other = m & ~target_bit
        if other == 0:
            return None, 1
        # Lex-first conflict cube = lowest set bit
        lsb = other & -other
        cidx = lsb.bit_length() - 1
        return cidx, bin(m).count("1")

    S = sorted(set(init_cells))
    queries = 0
    added = 0
    while True:
        queries += 1
        cidx, _ = conflict_oracle(S)
        if cidx is None:
            break
        conf = cubes[cidx]
        # Lex-first differing cell
        diff = next(p for p in range(64) if conf[p] != target[p])
        S.append(diff)
        S.sort()
        added += 1

    # Unrestricted pruning in fixed lexicographic order of S
    V = list(S)
    for p in V:
        queries += 1
        S_minus = [q for q in S if q != p]
        cidx, _ = conflict_oracle(S_minus)
        if cidx is None:
            S = S_minus

    # Independently verify uniqueness and global criticality
    cidx, ncomp = conflict_oracle(S)
    assert cidx is None and ncomp == 1
    for p in S:
        c2, _ = conflict_oracle([q for q in S if q != p])
        assert c2 is not None

    return {"final_size": len(S), "added": added, "queries": queries}


def family_aware_min(target_idx: int, fam_cubes: list[bytes]) -> int:
    """Exact minimum family-aware defining-set size d_F(L) over all 64 cells."""
    tf = fam_cubes[target_idx]
    others = [fam_cubes[i] for i in range(len(fam_cubes)) if i != target_idx]
    all_ones = (1 << len(others)) - 1
    agree = []
    for p in range(64):
        m = 0
        v = tf[p]
        for oi, of in enumerate(others):
            if of[p] == v:
                m |= (1 << oi)
        agree.append(m)
    cands = [p for p in range(64) if agree[p] != all_ones]
    for sz in range(1, 7):
        for comb in itertools.combinations(cands, sz):
            m = agree[comb[0]]
            for p in comb[1:]:
                m &= agree[p]
                if m == 0:
                    return sz
    raise RuntimeError("d_F > 6 unexpected")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        default=str(REPO / "data" / "ablations" / "n4_greedy_ablation_576.json"),
    )
    args = parser.parse_args()

    t0 = time.time()
    print("Enumerating all 55,296 order-4 Latin cubes...")
    cubes = enumerate_all_order4_cubes()
    cube_to_idx = {c: i for i, c in enumerate(cubes)}
    masks = build_position_bitmasks(cubes)
    print(f"Done in {time.time() - t0:.2f}s.")

    # Load exact global minima for verification
    ga = json.loads((REPO / "data" / "n4_global_min" / "exp_a_n4k3_global_min.json").read_text())["results"]
    ex4 = json.loads((REPO / "data" / "exact_closure" / "n4_x0_exact_closure.json").read_text())

    C2s = all_ls_with_fixed_row(4, 0)
    C3s = all_ls_with_fixed_col(4, 0)
    fam_cubes = []
    targets = []
    for i2, C2 in enumerate(C2s):
        for i3, C3 in enumerate(C3s):
            L = build_L(C2, C3, 4)
            flat = bytes(L[a][b][c] for a in range(4) for b in range(4) for c in range(4))
            D2 = find_minimal_defining_set(C2, C2s)
            D3 = find_minimal_defining_set(C3, C3s)
            E_star = build_E_star(embed_e2(D2, C2, 4), embed_e3(D3, C3, 0))
            e_cells = sorted(a * 16 + b * 4 + c for (a, b, c, _) in E_star)
            fam_cubes.append(flat)
            targets.append((i2, i3, flat, e_cells))

    # Example 1: E* U O check for cyclic cube
    cyc_bytes = bytes((a + b + c) % 4 for a in range(4) for b in range(4) for c in range(4))
    cyc_e_star = [(0, 0, 1), (0, 3, 3), (1, 0, 0), (3, 3, 0)]
    overlap_O = [(0, b, 0) for b in range(4)]
    all_mask = (1 << len(cubes)) - 1
    m_eo = all_mask
    for a, b, c in set(cyc_e_star) | set(overlap_O):
        p = a * 16 + b * 4 + c
        m_eo &= masks[p][cyc_bytes[p]]
    e_union_o_completions = bin(m_eo).count("1")
    print(f"Example 1 E* U O (|S|={len(set(cyc_e_star)|set(overlap_O))}) global completions: {e_union_o_completions}")
    assert e_union_o_completions == 6

    rng = random.Random(7)
    records = []
    for idx, (i2, i3, flat, e_cells) in enumerate(targets):
        assert len(e_cells) == ex4[idx]["E_star_size"]
        gmin = ga[idx]["global_min"]
        tidx = cube_to_idx[flat]

        rand_cells = sorted(rng.sample(range(64), len(e_cells)))
        r_seed = run_alg1_exact(tidx, flat, e_cells, cubes, masks)
        r_rand = run_alg1_exact(tidx, flat, rand_cells, cubes, masks)
        r_empty = run_alg1_exact(tidx, flat, [], cubes, masks)
        df = family_aware_min(idx, fam_cubes)

        records.append({
            "idx": idx,
            "C2_index": i2,
            "C3_index": i3,
            "global_min": gmin,
            "exact_seeded_size": ex4[idx]["E_aug_size"],
            "e_star_size": len(e_cells),
            "family_aware_min": df,
            "alg1_seeded": r_seed,
            "alg1_random_same_size": r_rand,
            "alg1_empty": r_empty,
        })

    def summarize(key):
        sz = [r[key]["final_size"] for r in records]
        qs = [r[key]["queries"] for r in records]
        opt = sum(r[key]["final_size"] == r["global_min"] for r in records)
        return {
            "mean_size": round(statistics.mean(sz), 4),
            "mean_queries": round(statistics.mean(qs), 4),
            "optimal_count": opt,
            "optimal_rate": round(opt / len(records), 4),
        }

    df_vals = [r["family_aware_min"] for r in records]
    df_lt_estar = sum(r["family_aware_min"] < r["e_star_size"] for r in records)
    cyc_rec = next(r for r, (_, _, f, _) in zip(records, targets) if f == cyc_bytes)

    summary = {
        "n": 4,
        "k": 3,
        "x": 0,
        "targets": len(records),
        "rng_seed": 7,
        "example1_e_star_union_O_completions": e_union_o_completions,
        "family_aware_min_dist": {str(v): df_vals.count(v) for v in sorted(set(df_vals))},
        "family_aware_min_lt_e_star": df_lt_estar,
        "cyclic_family_aware_min": cyc_rec["family_aware_min"],
        "cyclic_e_star_size": cyc_rec["e_star_size"],
        "alg1_seeded": summarize("alg1_seeded"),
        "alg1_random_same_size": summarize("alg1_random_same_size"),
        "alg1_empty": summarize("alg1_empty"),
        "elapsed_s": round(time.time() - t0, 2),
    }

    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"summary": summary, "records": records}, indent=1))
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("Wrote:", out_path)


if __name__ == "__main__":
    main()
