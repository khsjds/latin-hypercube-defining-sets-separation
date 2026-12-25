"""Proof-check every Table 2 witness, then run 10 contamination tests that the
pipeline must reject.

Usage:
    PROOFCHECK_BIN_DIR=/path/to/bin python3 -B scripts/run_proofcheck_table2.py [--out PATH]
"""
import argparse, itertools, json, os, random, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from proofcheck import Encoding, RejectedInput, decide, cells, is_latin

REPO = os.path.dirname(HERE)
REL = os.path.join(REPO, "data", "cyclic_attainment")
DEFAULT_OUT = os.path.join(REPO, "data", "proofcheck", "table2_and_controls.json")
parser = argparse.ArgumentParser(description="DRAT/LRAT proof-check Table 2 witnesses and contamination tests.")
parser.add_argument("--out", default=DEFAULT_OUT, help="Output JSON path (default overwrites archived data/proofcheck/table2_and_controls.json).")
args = parser.parse_args()
out_path = os.path.abspath(args.out)
os.makedirs(os.path.dirname(out_path), exist_ok=True)

def cyclic(n, k, x=0):
    return {c: (c[0] - x + sum(c[1:])) % n for c in cells(n, k)}

def witnesses():
    srcs = []
    b = json.load(open(os.path.join(REL, "exp_b_n4k4_cyclic.json")))["results"]
    srcs += [("exp_b", "k3", 4, 3, b["k3"]), ("exp_b", "k4", 4, 4, b["k4"])]
    c = json.load(open(os.path.join(REL, "exp_c_extend_n4k5.json")))["results"]["n4k5"]
    srcs.append(("exp_c", "n4k5", 4, 5, c))
    d = json.load(open(os.path.join(REL, "exp_d_n6k3.json")))
    srcs.append(("exp_d", "n6k3", 6, 3, d))
    for f, case, n, k, rec in srcs:
        for key, val in rec.items():
            if isinstance(val, dict):
                S = val.get("witness", val.get("set"))
                if S is not None:
                    yield f"{f}:{case}:{key}", n, k, [tuple(s) for s in S], val

log = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "table2": [], "deletion_controls": [], "contamination": []}
fail = []

# ---------- 1. Table 2 witnesses ----------
for name, n, k, S, meta in witnesses():
    L = cyclic(n, k)
    t = time.time(); r = decide(n, k, L, S); dt = round(time.time() - t, 2)
    expected_size = meta.get("opt_size", meta.get("size"))
    entry = {"name": name, "n": n, "k": k, "size": len(S), "recorded_size": expected_size,
             "verdict": r["verdict"], "seconds": dt, "proof_bytes": r.get("proof_bytes"), "reason": r.get("reason")}
    log["table2"].append(entry); print("T2", entry, flush=True)
    if r["verdict"] != "UNIQUE" or len(S) != expected_size or len(set(S)) != len(S):
        fail.append(("table2", name))

# ---------- 2. Over-constraint controls: deleting any cell of a critical witness must give a checked second completion ----------
for name, n, k, S, meta in witnesses():
    if not (name.endswith("exact_global_min") or name.endswith("closure_unrestricted")):
        continue
    L = cyclic(n, k); ok = 0
    for c in S:
        r = decide(n, k, L, [s for s in S if s != c])
        ok += r["verdict"] == "NOT_UNIQUE"
    entry = {"name": name, "cells": len(S), "deletions_with_checked_second_completion": ok}
    log["deletion_controls"].append(entry); print("DEL", entry, flush=True)
    if ok != len(S):
        fail.append(("deletion", name))

# ---------- 3. Contamination tests (each must be rejected) ----------
n, k = 4, 3
L = cyclic(n, k)
W = next(S for name, nn, kk, S, _ in witnesses() if name == "exp_b:k3:exact_global_min")

def expect(label, fn, want):
    try:
        r = fn(); got = r["verdict"]; why = r.get("reason")
    except RejectedInput as e:
        got, why = "REJECTED_INPUT", str(e)
    entry = {"test": label, "expected": want, "got": got, "reason": why, "pass": got == want}
    log["contamination"].append(entry); print("CON", entry, flush=True)
    if got != want:
        fail.append(("contamination", label))

# 3a wrong value in a fixed cell: the target no longer agrees, so it is not a uniqueness question at all
Lbad = dict(L); c0 = W[0]; Lbad_val = (L[c0] + 1) % n
def wrong_value():
    M = dict(L); M[c0] = Lbad_val      # target with one corrupted entry is not Latin
    return decide(n, k, M, W)
expect("one fixed value corrupted (target no longer Latin)", wrong_value, "REJECTED_INPUT")

# 3b non-Latin target (two entries swapped)
def swapped():
    M = dict(L); a, b = (0, 0, 0), (0, 0, 1); M[a], M[b] = M[b], M[a]
    return decide(n, k, M, W)
expect("non-Latin target (two entries of one line swapped)", swapped, "REJECTED_INPUT")

# 3c a too-small set (known non-unique) must come back NOT_UNIQUE with a checked model
expect("seed-only set (4 cells, 391 alternatives known)",
       lambda: decide(n, k, L, [tuple(s) for s in json.load(open(os.path.join(REL, "exp_b_n4k4_cyclic.json")))["results"]["k3"]["exact_seed_conditioned"]["witness"]][:4]),
       "NOT_UNIQUE")

# 3d proof tampering: truncate DRAT, corrupt LRAT, swap in a proof of another instance
def tamper_factory(kind_target, action):
    def tamper(kind, path):
        if kind != kind_target:
            return
        data = open(path, "rb").read()
        if action == "truncate":
            open(path, "wb").write(data[: len(data) // 2])
        elif action == "corrupt_hint":
            lines = data.decode().splitlines()
            i = len(lines) // 2
            parts = lines[i].split()
            z = parts.index("0")                       # end of the clause literals; hints follow
            if z + 1 < len(parts) - 1:
                parts[z + 1] = str(int(parts[z + 1]) + 1)
            lines[i] = " ".join(parts)
            open(path, "w").write("\n".join(lines) + "\n")
        elif action == "empty":
            open(path, "wb").write(b"")
    return tamper
expect("DRAT proof truncated to half", lambda: decide(n, k, L, W, tamper=tamper_factory("drat", "truncate")), "ERROR")
expect("DRAT proof emptied", lambda: decide(n, k, L, W, tamper=tamper_factory("drat", "empty")), "ERROR")
expect("LRAT hint altered in one step", lambda: decide(n, k, L, W, tamper=tamper_factory("lrat", "corrupt_hint")), "ERROR")
expect("LRAT proof truncated to half", lambda: decide(n, k, L, W, tamper=tamper_factory("lrat", "truncate")), "ERROR")

# proof from a different instance (the k=4 global-min witness) checked against this CNF
def foreign_proof():
    tmp = tempfile.mkdtemp()
    W4 = next(S for name, nn, kk, S, _ in witnesses() if name == "exp_b:k4:exact_global_min")
    other = tempfile.mkdtemp(); decide(4, 4, cyclic(4, 4), W4, workdir=other)
    def tamper(kind, path):
        if kind in ("drat", "lrat"):
            shutil.copy(os.path.join(other, "f." + kind), path)
    return decide(n, k, L, W, workdir=tmp, tamper=tamper)
expect("proof of a different instance substituted", foreign_proof, "ERROR")

# 3e CNF tampering: an extra clause false on the target (over-constraint) must be caught before solving
enc = Encoding(n, k)
bogus = [[enc.var((3, 3, 3), (L[(3, 3, 3)] + 1) % n)]]          # forces a wrong symbol at a free cell
expect("bogus over-constraining clause added to a NON-unique set",
       lambda: decide(n, k, L, W[:-1], extra_clauses=bogus), "REJECTED")

# 3f an over-constraint that the target satisfies cannot be caught by the target audit; it is caught
#    by the deletion controls instead (step 2).  Demonstrate: forcing every free cell to its target value
#    makes a non-unique set look unique, and the deletion control for that set then fails.
force = [[enc.var(c, L[c])] for c in cells(n, k) if c not in set(W)]
def hidden_overconstraint():
    # run the step-2 deletion control through the faulty encoder: it must notice
    passed = sum(decide(n, k, L, [s for s in W if s != c], extra_clauses=force)["verdict"] == "NOT_UNIQUE" for c in W)
    return {"verdict": "CAUGHT_BY_DELETION_CONTROL" if passed < len(W) else "MISSED",
            "reason": f"{passed}/{len(W)} deletions still showed a second completion"}
expect("over-constraint consistent with the target (all free cells forced)", hidden_overconstraint,
       "CAUGHT_BY_DELETION_CONTROL")

log["failures"] = fail
log["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
json.dump(log, open(out_path, "w"), indent=1, default=str)
print("WROTE:", out_path)
print("FAILURES:", fail if fail else "none")
sys.exit(1 if fail else 0)
