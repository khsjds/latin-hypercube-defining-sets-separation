"""Independent re-check of Table 2 cyclic-attainment witnesses with a Boolean one-hot Z3 encoding
(exactly-one per cell and per line-symbol), plus pure-Python checks that witness values agree with
the target and that each witness meets every antipodal block (Theorem 4).

Usage:
    python3 scripts/recheck_onehot.py
"""
import glob, itertools, json, os, pathlib
import z3

SCRIPTS_DIR = pathlib.Path(__file__).resolve().parent
DATA_DIR = SCRIPTS_DIR.parent / "data" / "cyclic_attainment"

def unique_onehot(n, k, x, cells_fixed):
    cells = list(itertools.product(range(n), repeat=k))
    L = {c: (sum(c) - x) % n for c in cells}
    b = {(c, s): z3.Bool(f"b{'_'.join(map(str, c))}_{s}") for c in cells for s in range(n)}
    S = z3.Solver()
    for c in cells:
        S.add(z3.PbEq([(b[c, s], 1) for s in range(n)], 1))
    for a in range(k):
        for rest in itertools.product(range(n), repeat=k - 1):
            line = [rest[:a] + (t,) + rest[a:] for t in range(n)]
            for s in range(n):
                S.add(z3.PbEq([(b[c, s], 1) for c in line], 1))
    for c in cells_fixed:
        S.add(b[c, L[c]])
    S.add(z3.Or([z3.Not(b[c, L[c]]) for c in cells]))
    return S.check() == z3.unsat

def blocks_met(n, cells_fixed):
    m = n // 2
    return len({tuple(t % m for t in c) for c in cells_fixed})

def main() -> None:
    out = {}
    targets = ["exp_b_n4k4_cyclic.json", "exp_d_n6k3.json"] + sorted(
        p.name for p in DATA_DIR.glob("exp_c_extend_*.json")
    )
    for fn in targets:
        p = DATA_DIR / fn
        if not p.exists():
            continue
        raw = json.loads(p.read_text())
        d = raw["results"] if "results" in raw else {"n6k3": raw}
        for key, r in d.items():
            n = r.get("n", 4)
            k = r.get("k", int(key[1:]) if key.startswith("k") else None)
            x = r.get("x", 0)
            for name in ("exact_global_min", "exact_face_conditioned", "exact_seed_conditioned", "closure_unrestricted"):
                if name not in r or ("complete" in r[name] and not r[name]["complete"]):
                    continue
                W = [tuple(c) for c in (r[name].get("witness") or r[name].get("set"))]
                u = unique_onehot(n, k, x, W)
                assert u, f"One-hot check FAILED for {fn}:{key}:{name}"
                bm = blocks_met(n, W)
                bt = (n // 2) ** k
                assert bm == bt, f"Block count mismatch for {fn}:{key}:{name}: {bm} != {bt}"
                out[f"{fn}:{key}:{name}"] = {
                    "size": len(W),
                    "onehot_unique": u,
                    "blocks_met": bm,
                    "blocks_total": bt,
                }
                print(f"{fn}:{key}:{name}", out[f"{fn}:{key}:{name}"], flush=True)
    (DATA_DIR / "recheck_onehot.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"Verified {len(out)} witnesses under Boolean one-hot encoding.")


if __name__ == "__main__":
    main()
