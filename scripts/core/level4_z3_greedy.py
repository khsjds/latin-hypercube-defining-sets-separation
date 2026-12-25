"""
Level-4 (global critical set) augmentation via SMT counterexample-guided
search, scalable to n=5 where exact enumeration is infeasible.

Why not the exact hitting-set method (level4_hitting_set.py) at n=5:
  A single n=5 pair has thousands of Level-3 conflict cubes (2458+ found in
  120s of z3 enumeration, still not exhausted) versus 7-391 (mean 119.8,
  full range over all 576 pairs) at n=4. Enumerating all of them to compute
  a true minimum hitting set does not finish in reasonable time at n=5.

Method (counterexample-guided, single SAT/UNSAT decisions instead of full
enumeration):
  Round: does a Latin n-cube L' != target exist consistent with the current
  fixed cells E (encoded as a z3 CSP: Distinct per line + E's fixed values)?
    - UNSAT -> E is now a genuine Level-3 global defining set. Stop.
    - SAT   -> found ONE conflict cube C. Add one cell where C != target
               (with target's value) to E. Repeat.
  Then minimize: for each cell in E, try removing it and re-check UNSAT with
  the reduced set; if still UNSAT, drop it. Result is inclusion-minimal
  (Level 4), though not necessarily minimum cardinality (the greedy
  round-by-round choice of which conflict cell to add is not optimized).

  IMPORTANT CAVEAT: minimize_level3() with protect=None (the "unrestricted
  pruning" mode) iterates over ALL cells of E -- both the original E_star
  cells and the newly-added ones -- with no distinction between them. It
  does NOT guarantee E_star stays a subset of the final result. So the
  unrestricted-pruning output should be described as "a global critical set
  derived from E_star by augmentation and pruning," NOT as "E_star plus an
  augmentation" -- that framing is only accurate for the exact n=3,4 method
  in level4_hitting_set.py (which never prunes E_star cells; verified
  584/584) or for this script's "E*-protected pruning" mode (protect=
  E_star's cells, guarantees E_star stays a subset by construction, but is
  then only minimal among the added cells, not necessarily Level 4 in the
  strict sense). run_sample_dual() below computes and reports both modes.

Result (200-pair sample, F_5(0), seed=7 -- see run_n5_dual_200.py and
paper Table 3(a) for the full reproduction and writeup):
  All 200 pairs succeeded under both pruning modes.
  Unrestricted pruning: |E**| range 11-17, mean 13.38 (out of 125 cells);
  genuine Level 4 (inclusion-minimal) in all 200 cases; E_star preserved
  in only 58/200 (29%).
  E*-protected pruning: |E**| range 12-18, mean 14.04; E_star preserved in
  200/200 (100%) by construction, but not necessarily Level 4 in the
  strict sense (minimal only among the added cells).
  NOTE: this is a random sample, not exhaustive (F_5(0) has 1,806,336
  pairs) -- treat as strong evidence for the tested pairs, not a proof for
  all n=5.

Requires: pip install z3-solver
"""
import sys
import os
import time
import random
import hashlib
import json

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase4_verify import (
    all_ls_with_fixed_row, all_ls_with_fixed_col, build_L, is_latin_cube,
    find_defining_set_fast, embed_e2, embed_e3, build_E_star,
)


def cube_hash(cube):
    """SHA-256 of a nested-list Latin square/cube, canonical via json.dumps
    (same convention as verify_audit.py's sq_hash / phase4_verify.py's
    sq_hash)."""
    return hashlib.sha256(
        json.dumps(cube, separators=(',', ':')).encode()
    ).hexdigest()


def cell_key(cell):
    """JSON object keys must be strings; "a1,a2,a3" for a cell tuple."""
    return ",".join(str(c) for c in cell)
# z3 is imported lazily inside the functions that actually need it (not at
# module level), so that importing this module for its non-solver utilities
# (cube_hash, cell_key, cube_diff) does not require z3-solver to be
# installed -- used by verify_n5_dual.py's --witness-only mode.


def build_base_constraints(n):
    from z3 import Int, Distinct
    L = [[[Int(f"L_{a1}_{a2}_{a3}") for a3 in range(n)]
          for a2 in range(n)] for a1 in range(n)]
    constraints = []
    for a1 in range(n):
        for a2 in range(n):
            for a3 in range(n):
                constraints.append(L[a1][a2][a3] >= 0)
                constraints.append(L[a1][a2][a3] < n)
    for a2 in range(n):
        for a3 in range(n):
            constraints.append(Distinct([L[a1][a2][a3] for a1 in range(n)]))
    for a1 in range(n):
        for a3 in range(n):
            constraints.append(Distinct([L[a1][a2][a3] for a2 in range(n)]))
    for a1 in range(n):
        for a2 in range(n):
            constraints.append(Distinct([L[a1][a2][a3] for a3 in range(n)]))
    return L, constraints


class TargetInconsistentError(ValueError):
    """Either (a) target itself is not a valid Latin n-cube, or (b) E_dict
    fixes some cell to a value target does not have there. "Does E force
    uniqueness of target" is only a meaningful question when target is
    itself a genuine completion satisfying E; if either fails, an UNSAT
    verdict would be vacuous (the base constraints, or E_dict, could be
    infeasible for every Latin cube -- including target -- for reasons
    having nothing to do with E forcing target specifically) rather than a
    genuine uniqueness certificate."""


def check_unique(target, E_dict, n, L, base_constraints, timeout_ms=None):
    """Returns (True, None) if E forces uniqueness (target is the only
    completion); (False, conflict_cube) if another completion exists.
    Raises TargetInconsistentError if target is not itself a valid Latin
    cube, or if E_dict disagrees with target anywhere -- see the class
    docstring for why both preconditions matter."""
    if not is_latin_cube(target, n):
        raise TargetInconsistentError(
            "target is not a valid Latin cube (fails row/column/line "
            "Distinct constraints) -- the uniqueness question is not "
            "well-posed for an invalid target"
        )
    for (a1, a2, a3), v in E_dict.items():
        if target[a1][a2][a3] != v:
            raise TargetInconsistentError(
                f"E_dict fixes ({a1},{a2},{a3})={v} but target has "
                f"{target[a1][a2][a3]} there"
            )
    from z3 import Solver, Or, sat, unsat
    s = Solver()
    if timeout_ms:
        s.set("timeout", timeout_ms)
    for c in base_constraints:
        s.add(c)
    for (a1, a2, a3), v in E_dict.items():
        s.add(L[a1][a2][a3] == v)
    s.add(Or([L[a1][a2][a3] != target[a1][a2][a3]
               for a1 in range(n) for a2 in range(n) for a3 in range(n)]))
    res = s.check()
    if res == unsat:
        return True, None
    if res == sat:
        m = s.model()
        sol = tuple(tuple(tuple(m.evaluate(L[a1][a2][a3]).as_long()
                                 for a3 in range(n)) for a2 in range(n)) for a1 in range(n))
        return False, sol
    return None, None


def cube_diff(alt, target, n):
    """(position, alt-value) pairs where alt disagrees with target. Together
    with target, this reconstructs alt in full -- a compact, independently
    verifiable representation of a Z3-returned conflict cube."""
    return [
        (a1, a2, a3, alt[a1][a2][a3])
        for a1 in range(n) for a2 in range(n) for a3 in range(n)
        if alt[a1][a2][a3] != target[a1][a2][a3]
    ]


def greedy_augment_to_level3(target, E_star, n, verbose=False, round_timeout_ms=None):
    """Returns (E_final, added, rounds, elapsed, conflict_diffs):
    conflict_diffs[i] is cube_diff() of the SAT model found in round i+1
    (the witness that E was not yet Level-3 at that point), for every round
    except the final UNSAT one."""
    L, base = build_base_constraints(n)
    E_dict = {(a1, a2, a3): v for (a1, a2, a3, v) in E_star}
    added = []
    conflict_diffs = []
    rounds = 0
    t0 = time.time()
    while True:
        rounds += 1
        unique, conflict = check_unique(target, E_dict, n, L, base, round_timeout_ms)
        if unique is None:
            return None, added, rounds, time.time() - t0, conflict_diffs
        if unique:
            break
        conflict_diffs.append(cube_diff(conflict, target, n))
        diff_cell = next(
            (a1, a2, a3)
            for a1 in range(n) for a2 in range(n) for a3 in range(n)
            if conflict[a1][a2][a3] != target[a1][a2][a3]
        )
        v = target[diff_cell[0]][diff_cell[1]][diff_cell[2]]
        E_dict[diff_cell] = v
        added.append((*diff_cell, v))
        if verbose:
            print(f"  round {rounds}: add cell {diff_cell}")
    E_final = frozenset(E_star) | frozenset(added)
    return E_final, added, rounds, time.time() - t0, conflict_diffs


def minimize_level3(target, E, n, protect=None, verbose=False):
    """
    Remove cells one at a time when removal preserves global uniqueness.

    protect: optional set of (a1,a2,a3) positions that are never candidates
    for removal. Two uses:
      - protect=None (default): unrestricted pruning -> a true Level-4
        global critical set (inclusion-minimal over ALL cells). May remove
        cells originally from E_star.
      - protect=E_star_positions: E*-preserving pruning -> only newly-added
        cells are candidates for removal, so E_star subset final set is
        guaranteed by construction. Result is a minimal-under-this-
        restriction global defining set, NOT necessarily a true (fully
        unrestricted) critical set -- some E_star cell could still be
        globally redundant but is deliberately kept to preserve the
        family-critical core.

    Returns (E_min, removed, private_witnesses, removal_order):
      - private_witnesses: {cell: conflict_diff} for every RETAINED,
        NON-protected cell -- i.e. cells actually tested for removal and
        kept because removing them broke uniqueness. conflict_diff is
        cube_diff() of a Latin n-cube agreeing with the (reduced) fixed set
        but differing from target; reconstructible and independently
        checkable without a solver (see cube_diff()).
        Protected cells are NEVER given a witness here: they were not
        tested, so "retained" for them is not evidence of necessity (see
        module docstring's caveat on E*-protected pruning not being
        Level 4 in the strict sense).
      - removal_order: the exact cell order candidates were offered in,
        captured before any removal (implementation's underlying
        frozenset-iteration order -- see paper Section VII-E).
    """
    protect = protect or frozenset()
    L, base = build_base_constraints(n)
    E_dict = {(a1, a2, a3): v for (a1, a2, a3, v) in E}
    removal_order = list(E_dict.keys())
    removed = []
    private_witnesses = {}
    for cell in removal_order:
        if cell in protect:
            continue
        v = E_dict.pop(cell)
        unique, conflict = check_unique(target, E_dict, n, L, base)
        if unique:
            removed.append((*cell, v))
        else:
            E_dict[cell] = v
            private_witnesses[cell] = cube_diff(conflict, target, n)
    E_min = frozenset((c[0], c[1], c[2], v) for c, v in E_dict.items())
    return E_min, removed, private_witnesses, removal_order


def run_sample_dual(n=5, x=0, sample_size=30, seed=7, verbose=True, log_fn=print):
    """
    For each sampled pair, compute BOTH pruning variants:
      - unrestricted: true Level-4 global critical set (may drop E* cells)
      - E*-protected: E* preserved as a subset by construction
    Reports the full audit columns needed for the paper table, plus (schema
    v2) enough data for a solver-free --witness-only re-check: class
    indices, target hash, canonical E*, every augmentation cell with its
    SAT conflict-cube witness, both final certificates, both removal
    orders, and private-conflict witnesses for every retained cell that
    was actually tested for removal (see minimize_level3()'s docstring for
    why protected E* cells never get one). Sampling is by index pair
    (C2_index, C3_index), not by direct object sampling, but produces the
    identical selection as the original object-sampling code for the same
    seed (random.Random(seed).sample gives the same result on a population
    of tuples as on range(len(population)) mapped back through it --
    verified directly before this refactor, not assumed).
    """
    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    rng = random.Random(seed)
    all_pairs_idx = [(i2, i3) for i2 in range(len(C2_class)) for i3 in range(len(C3_class))]
    sample_idx = rng.sample(all_pairs_idx, sample_size)

    results = []
    t_start = time.time()
    for idx, (i2, i3) in enumerate(sample_idx):
        C2, C3 = C2_class[i2], C3_class[i3]
        target = build_L(C2, C3, n)
        D_C2 = find_defining_set_fast(C2, C2_class)
        D_C3 = find_defining_set_fast(C3, C3_class)
        E_star = build_E_star(embed_e2(D_C2, C2, n), embed_e3(D_C3, C3, x))
        E_star_positions = {(a1, a2, a3) for (a1, a2, a3, v) in E_star}

        t0 = time.time()
        E_final, added, rounds, _, conflict_diffs = greedy_augment_to_level3(target, E_star, n)
        if E_final is None:
            if verbose:
                log_fn(f"[{idx+1}/{sample_size}] TIMEOUT during augmentation, skipping")
            continue

        E_min_unrestricted, removed_u, witnesses_u, order_u = minimize_level3(
            target, E_final, n)
        E_min_protected, removed_p, witnesses_p, order_p = minimize_level3(
            target, E_final, n, protect=frozenset(E_star_positions))
        t1 = time.time()

        removed_u_positions = {(c[0], c[1], c[2]) for c in removed_u}
        orig_removed_unrestricted = len(removed_u_positions & E_star_positions)
        e_star_preserved_unrestricted = orig_removed_unrestricted == 0
        e_star_preserved_protected = E_star_positions <= {
            (a1, a2, a3) for (a1, a2, a3, v) in E_min_protected}

        r = {
            "idx": idx + 1,
            "C2_index": i2,
            "C3_index": i3,
            "target_sha256": cube_hash(target),
            "E_star": sorted(list(c) for c in E_star),
            "|E*|": len(E_star),
            "rounds": rounds,
            "|added|": len(added),
            "augmentation": {
                "added_cells": [list(c) for c in added],
                "conflict_diffs": [[list(d) for d in diff] for diff in conflict_diffs],
            },
            "|E**|_unrestricted": len(E_min_unrestricted),
            "orig_E*_removed_unrestricted": orig_removed_unrestricted,
            "E*_preserved_unrestricted": e_star_preserved_unrestricted,
            "|E**|_protected": len(E_min_protected),
            "E*_preserved_protected": e_star_preserved_protected,
            "unrestricted": {
                "removal_order": [list(c) for c in order_u],
                "removed_cells": [list(c) for c in removed_u],
                "final_certificate": sorted(list(c) for c in E_min_unrestricted),
                "private_witnesses": {
                    cell_key(cell): [list(d) for d in diff]
                    for cell, diff in witnesses_u.items()
                },
            },
            "protected": {
                "removal_order": [list(c) for c in order_p],
                "removed_cells": [list(c) for c in removed_p],
                "final_certificate": sorted(list(c) for c in E_min_protected),
                "private_witnesses": {
                    cell_key(cell): [list(d) for d in diff]
                    for cell, diff in witnesses_p.items()
                },
            },
            "time_s": t1 - t0,
        }
        results.append(r)
        if verbose:
            log_fn(f"[{idx+1}/{sample_size}] |E*|={r['|E*|']}  "
                  f"unrestricted: |E**|={r['|E**|_unrestricted']} "
                  f"E*_preserved={r['E*_preserved_unrestricted']} "
                  f"(orig_removed={r['orig_E*_removed_unrestricted']})  |  "
                  f"protected: |E**|={r['|E**|_protected']} "
                  f"E*_preserved={r['E*_preserved_protected']}  "
                  f"time={r['time_s']:.1f}s  (elapsed_total={time.time()-t_start:.0f}s)")

    if verbose and results:
        sizes_u = [r["|E**|_unrestricted"] for r in results]
        sizes_p = [r["|E**|_protected"] for r in results]
        n_preserved_u = sum(1 for r in results if r["E*_preserved_unrestricted"])
        n_preserved_p = sum(1 for r in results if r["E*_preserved_protected"])
        log_fn(f"\n{'='*70}")
        log_fn(f"n={n}: {len(results)}/{sample_size} pairs succeeded.")
        log_fn(f"UNRESTRICTED (true Level-4 critical set):")
        log_fn(f"  |E**|: min={min(sizes_u)}, max={max(sizes_u)}, mean={sum(sizes_u)/len(sizes_u):.2f}")
        log_fn(f"  E* fully preserved: {n_preserved_u}/{len(results)} ({100*n_preserved_u/len(results):.0f}%)")
        log_fn(f"E*-PROTECTED (E* guaranteed preserved):")
        log_fn(f"  |E**|: min={min(sizes_p)}, max={max(sizes_p)}, mean={sum(sizes_p)/len(sizes_p):.2f}")
        log_fn(f"  E* fully preserved: {n_preserved_p}/{len(results)} (should be 100%)")
    return results


if __name__ == "__main__":
    run_sample_dual(n=5, x=0, sample_size=30, seed=7)