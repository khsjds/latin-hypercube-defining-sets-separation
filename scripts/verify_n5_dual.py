#!/usr/bin/env python3
"""
Independent verifier for n5_dual_pruning_sample.json (schema v2, written
by run_n5_dual_200.py / level4_z3_greedy.py's run_sample_dual()).

Two modes:

--witness-only (default; no z3-solver dependency, fast):
  1. Regenerates C2/C3 from the stored class indices and checks
     build_L(C2, C3, n) hashes to the stored target_sha256.
  2. Checks E_star agrees with the target at every stored cell.
  3. For every augmentation round, reconstructs the SAT conflict cube
     from its stored diff (target overridden at the diff positions) and
     checks it is a valid Latin cube that agrees with the E-state at
     that round -- confirming the round's cell-addition was justified
     without rerunning Z3. Every diff entry must genuinely differ from
     target (not just at least one -- a diff mixing real differences
     with a fabricated target-equal entry is rejected) and contain no
     duplicate coordinates.
  4. For every RETAINED cell with a private-conflict witness (both
     pruning modes), reconstructs that witness cube (same
     every-entry-genuine, no-duplicates check as above) and checks it is
     a valid Latin cube agreeing with the certificate-minus-that-cell
     state at the moment the cell was tested -- confirming necessity
     without a solver. Reconstructs the removal-order replay from
     removal_order + removed_cells to know exactly which other cells
     were already gone at that point.
  5. Confirms final_certificate == (E_star | added_cells) minus
     removed_cells, for both pruning modes.
  6. Protected-pruning invariant: no original E* cell may appear as a
     private_witnesses key under "protected" -- those cells were never
     tested (protected from removal), so a witness for one would
     falsely claim indispensability. This is the specific overclaim
     the schema was designed to make impossible to state by accident.

--full: everything above, PLUS reruns the two final Z3 UNSAT checks
  (does the final certificate really force global uniqueness?) via
  check_unique() -- the one claim --witness-only cannot validate
  without a solver, matching the paper's own disclosure that UNSAT
  results are trusted solver outputs, not independently certified
  proof objects. check_unique() itself first checks target is a valid
  Latin cube and that E agrees with it -- an UNSAT verdict against an
  invalid target or an inconsistent E is vacuous (the base constraints
  or E could be infeasible for every Latin cube, target included, for
  reasons unrelated to E actually forcing target specifically).

Usage:
  python3 verify_n5_dual.py n5_dual_pruning_sample.json --witness-only
  python3 verify_n5_dual.py n5_dual_pruning_sample.json --full
Exit code 0 if all checks pass, 1 otherwise.
"""
import sys
import os
import gzip
import json
import argparse

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "core"))
from phase4_verify import (
    all_ls_with_fixed_row, all_ls_with_fixed_col, build_L, is_latin_cube,
)
from level4_z3_greedy import cube_hash


def apply_diff(diff, target, n):
    """Reconstruct a full cube from target + a cube_diff() output.
    target may be an immutable nested-tuple (build_L's return type)."""
    cube = [[list(row) for row in layer] for layer in target]
    for a1, a2, a3, v in diff:
        cube[a1][a2][a3] = v
    return cube


def cells_from_list(cell_list):
    return {(c[0], c[1], c[2]): c[3] for c in cell_list}


def check_witness_cube(diff, target, n, expected_dict, errors, label):
    """A conflict-cube witness must be (a) nonempty, (b) contain no
    duplicate coordinates, (c) genuinely differ from target at EVERY
    listed entry -- not just at least one; a diff mixing real differences
    with a fabricated target-equal entry is not a faithful description of
    any single reconstructed cube -- (d) reconstruct to a valid Latin
    cube, (e) agree with expected_dict at every fixed position."""
    if not diff:
        errors.append(f"{label}: empty diff (no actual disagreement with target)")
        return
    positions = [(a1, a2, a3) for a1, a2, a3, v in diff]
    if len(positions) != len(set(positions)):
        errors.append(f"{label}: diff contains duplicate coordinates")
        return
    vacuous = [(a1, a2, a3) for a1, a2, a3, v in diff if target[a1][a2][a3] == v]
    if vacuous:
        errors.append(f"{label}: vacuous diff entries at {vacuous} -- these "
                       f"match target's own value there, so are not actual "
                       f"differences (a diff mixing real and fabricated "
                       f"entries does not faithfully describe one cube)")
        return
    cube = apply_diff(diff, target, n)
    if not is_latin_cube(cube, n):
        errors.append(f"{label}: reconstructed witness is not a valid Latin cube")
        return
    for (a1, a2, a3), v in expected_dict.items():
        if cube[a1][a2][a3] != v:
            errors.append(
                f"{label}: witness disagrees with fixed cell "
                f"({a1},{a2},{a3})={v}, got {cube[a1][a2][a3]}"
            )


def verify_record(r, n, C2_class, C3_class, errors):
    label_base = f"pair idx={r['idx']}"

    C2 = C2_class[r["C2_index"]]
    C3 = C3_class[r["C3_index"]]
    target = build_L(C2, C3, n)
    if cube_hash(target) != r["target_sha256"]:
        errors.append(f"{label_base}: target_sha256 mismatch")
        return  # nothing else is meaningful without the right target

    E_star_dict = cells_from_list(r["E_star"])
    for (a1, a2, a3), v in E_star_dict.items():
        if target[a1][a2][a3] != v:
            errors.append(f"{label_base}: E_star cell ({a1},{a2},{a3}) "
                           f"disagrees with target")

    # --- augmentation rounds ---
    added = r["augmentation"]["added_cells"]
    diffs = r["augmentation"]["conflict_diffs"]
    if len(diffs) != len(added):
        errors.append(f"{label_base}: augmentation round count mismatch "
                       f"({len(diffs)} diffs vs {len(added)} added cells)")
    E_running = dict(E_star_dict)
    for i, diff in enumerate(diffs):
        check_witness_cube(diff, target, n, E_running, errors,
                            f"{label_base} augmentation round {i+1}")
        if i < len(added):
            a1, a2, a3, v = added[i]
            if target[a1][a2][a3] != v:
                errors.append(
                    f"{label_base} augmentation round {i+1}: added cell "
                    f"({a1},{a2},{a3})={v} does not match target "
                    f"{target[a1][a2][a3]}"
                )
            elif (a1, a2, a3) not in {(d[0], d[1], d[2]) for d in diff}:
                # Position, not value: diff stores the *alternative* cube's
                # value at each differing position, but the algorithm fixes
                # the cell to *target's* value there -- they necessarily
                # differ (that's the whole point). Only the position is
                # required to be one of this round's witnessed differences.
                errors.append(
                    f"{label_base} augmentation round {i+1}: added cell "
                    f"({a1},{a2},{a3}) is not among this round's "
                    f"witnessed conflict-cube difference positions -- "
                    f"unjustified"
                )
            E_running[(a1, a2, a3)] = v
    E_final_dict = dict(E_running)  # E_star | added, fully assembled

    # --- both pruning modes ---
    E_star_positions = set(E_star_dict.keys())
    for mode in ("unrestricted", "protected"):
        m = r[mode]
        order = [tuple(c) for c in m["removal_order"]]
        removed_positions = {(c[0], c[1], c[2]) for c in m["removed_cells"]}
        witnesses = m["private_witnesses"]

        if mode == "protected":
            protected_witnessed = set(witnesses.keys()) & {
                ",".join(str(x) for x in p) for p in E_star_positions
            }
            if protected_witnessed:
                errors.append(
                    f"{label_base} protected: original E* cell(s) given a "
                    f"private witness -- would overclaim indispensability: "
                    f"{protected_witnessed}"
                )

        # replay removal order, reconstructing the state at each test
        state = dict(E_final_dict)
        protect = E_star_positions if mode == "protected" else set()
        for cell in order:
            if cell in protect:
                continue
            if cell not in state:
                errors.append(f"{label_base} {mode}: removal_order cell "
                               f"{cell} not in working set at test time")
                continue
            v = state.pop(cell)
            key = ",".join(str(x) for x in cell)
            if cell in removed_positions:
                if key in witnesses:
                    errors.append(f"{label_base} {mode}: removed cell "
                                   f"{cell} unexpectedly has a witness")
            else:
                state[cell] = v  # put it back, it was retained
                if key not in witnesses:
                    errors.append(f"{label_base} {mode}: retained cell "
                                   f"{cell} has no private witness")
                else:
                    expected = dict(state)
                    del expected[cell]
                    check_witness_cube(witnesses[key], target, n, expected,
                                        errors, f"{label_base} {mode} cell {cell}")

        final_dict = cells_from_list(m["final_certificate"])
        if final_dict != state:
            errors.append(f"{label_base} {mode}: final_certificate does not "
                           f"match replayed removal state (position or "
                           f"value mismatch)")


def verify_full_uniqueness(r, n, C2_class, C3_class, errors):
    from level4_z3_greedy import (
        build_base_constraints, check_unique, TargetInconsistentError,
    )
    C2 = C2_class[r["C2_index"]]
    C3 = C3_class[r["C3_index"]]
    target = build_L(C2, C3, n)
    L, base = build_base_constraints(n)
    for mode in ("unrestricted", "protected"):
        final_dict = cells_from_list(r[mode]["final_certificate"])
        try:
            unique, _ = check_unique(target, final_dict, n, L, base)
        except TargetInconsistentError as e:
            errors.append(f"pair idx={r['idx']} {mode}: {e}")
            continue
        if not unique:
            errors.append(f"pair idx={r['idx']} {mode}: final certificate "
                           f"does NOT force uniqueness under a fresh Z3 "
                           f"UNSAT recheck (SAT found)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json_path")
    ap.add_argument("--full", action="store_true",
                     help="also rerun final Z3 UNSAT checks (requires z3-solver)")
    ap.add_argument("--witness-only", action="store_true",
                     help="solver-free checks only (default)")
    args = ap.parse_args()

    if args.json_path.endswith(".gz"):
        with gzip.open(args.json_path, "rt", encoding="utf-8") as f:
            doc = json.load(f)
    else:
        with open(args.json_path, encoding="utf-8") as f:
            doc = json.load(f)
    n, x = doc["n"], doc["x"]
    if doc.get("schema_version") != 2:
        print(f"ERROR: expected schema_version 2, got {doc.get('schema_version')!r}")
        sys.exit(1)

    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)

    errors = []
    for r in doc["results"]:
        verify_record(r, n, C2_class, C3_class, errors)

    print(f"Witness-only checks: {len(doc['results'])} records, "
          f"{len(errors)} error(s).")

    if args.full:
        print("Running --full: rerunning final Z3 UNSAT checks "
              f"({len(doc['results'])} pairs x 2 modes)...")
        for r in doc["results"]:
            verify_full_uniqueness(r, n, C2_class, C3_class, errors)
        print(f"Full checks complete: {len(errors)} total error(s).")

    if errors:
        for e in errors[:50]:
            print(f"  FAIL: {e}")
        if len(errors) > 50:
            print(f"  ... and {len(errors) - 50} more")
        sys.exit(1)
    print("PASS")
    sys.exit(0)


if __name__ == "__main__":
    main()
