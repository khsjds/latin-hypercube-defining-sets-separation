"""Proof-check the 2,000 final certificates of the 1,000-pair n=5 closure dataset.

For each record: rebuild the target from its component indices, require its
SHA-256 to match the stored hash, require every certificate entry to agree with
the target, then decide uniqueness (UNSAT proof checked by drat-trim AND
lrat-check).  For the unrestricted (globally critical) certificate, also delete
each cell in turn and require a model-checked second completion (over-constraint
control through the same encoder).
Writes data/proofcheck/n5_proofcheck_<first>_<last>.json.

Usage:
    PROOFCHECK_BIN_DIR=/path/to/bin python3 -B scripts/run_proofcheck_n5.py [first last] [--out PATH]
"""
import argparse, gzip, hashlib, json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "core"))
from phase4_verify import all_ls_with_fixed_row, all_ls_with_fixed_col, build_L   # class order only
from proofcheck import decide, cells

n, k = 5, 3
data = json.load(gzip.open(os.path.join(REPO, "release_assets", "n5_dual_pruning_sample_1000.json.gz")))
recs = data["results"]
parser = argparse.ArgumentParser(description="DRAT/LRAT proof-check n=5 closure certificates.")
parser.add_argument("first", nargs="?", type=int, default=0, help="Start record index (inclusive).")
parser.add_argument("last", nargs="?", type=int, default=len(recs), help="End record index (exclusive).")
parser.add_argument("--out", default=None, help="Output JSON path (default overwrites data/proofcheck/n5_proofcheck_<first>_<last>.json).")
args = parser.parse_args()
lo, hi = args.first, args.last
out_path = os.path.abspath(args.out) if args.out else os.path.join(REPO, "data", "proofcheck", f"n5_proofcheck_{lo}_{hi}.json")
C2s, C3s = all_ls_with_fixed_row(n, 0), all_ls_with_fixed_col(n, col=0)

out = {"records": [], "failures": [], "range": [lo, hi], "started": time.strftime("%Y-%m-%d %H:%M:%S")}
t0 = time.time()
for i in range(lo, hi):
    r = recs[i]
    T = build_L(C2s[r["C2_index"]], C3s[r["C3_index"]], n)
    if hashlib.sha256(json.dumps(T, separators=(",", ":")).encode()).hexdigest() != r["target_sha256"]:
        out["failures"].append([i, "target hash mismatch"]); continue
    L = {c: T[c[0]][c[1]][c[2]] for c in cells(n, k)}
    row = {"idx": r["idx"]}
    for mode in ("unrestricted", "protected"):
        cert = [tuple(e) for e in r[mode]["final_certificate"]]
        if any(L[(a, b, c)] != v for a, b, c, v in cert) or len({e[:3] for e in cert}) != len(cert):
            out["failures"].append([i, mode, "certificate disagrees with target or repeats a cell"]); continue
        S = [e[:3] for e in cert]
        res = decide(n, k, L, S)
        row[mode] = {"size": len(S), "verdict": res["verdict"], "proof_bytes": res.get("proof_bytes")}
        if res["verdict"] != "UNIQUE":
            out["failures"].append([i, mode, res.get("reason", res["verdict"])])
        if mode == "unrestricted":
            ok = sum(decide(n, k, L, [s for s in S if s != c])["verdict"] == "NOT_UNIQUE" for c in S)
            row["unrestricted_deletions_ok"] = ok
            if ok != len(S):
                out["failures"].append([i, "deletion control", f"{ok}/{len(S)}"])
    out["records"].append(row)
    if (i + 1) % 50 == 0:
        print(f"{i+1}/{hi} done, {len(out['failures'])} failures, {time.time()-t0:.0f}s", flush=True)
out["seconds"] = round(time.time() - t0, 1)
out["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
os.makedirs(os.path.dirname(out_path), exist_ok=True)
json.dump(out, open(out_path, "w"), indent=1)
print("WROTE:", out_path)
print("DONE", len(out["records"]), "records,", len(out["failures"]), "failures:", out["failures"][:5], f"{out['seconds']}s")
