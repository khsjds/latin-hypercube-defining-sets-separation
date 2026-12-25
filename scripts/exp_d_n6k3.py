"""Exp D: n=6, k=3 cyclic cube; face-conditioned, seed-conditioned and closure stages
with a per-call Z3 timeout (Table 2 and Section 6.2)."""
import json, os, sys
import z3
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
DATA_OUT = os.path.join(os.path.dirname(here), "data", "cyclic_attainment")
import exp_b_n4k4_cyclic as B
import exp_c_extend as C

TIMEOUT_MS = 600000


class TOracle(B.Oracle):
    def __init__(self, k):
        super().__init__(k); self.s.set("timeout", TIMEOUT_MS); self.unknowns = 0
    def conflict(self, fixed):
        self.calls += 1
        self.s.push()
        for i in fixed:
            self.s.add(self.v[i] == self.L[i])
        r = self.s.check(); alt = None
        if r == z3.sat:
            mdl = self.s.model(); alt = [mdl.eval(v).as_long() for v in self.v]
        self.s.pop()
        if r == z3.unknown:
            self.unknowns += 1
            raise TimeoutError("z3 unknown")
        return alt


def main():
    n, k, x = 6, 3, 0
    B.N, B.X, B.M = n, x, n // 2
    os.makedirs(DATA_OUT, exist_ok=True)
    def log(s):
        print(s, flush=True)
    m = n // 2
    D2, D3 = C.component_seed(n, x, 2), C.component_seed(n, x, 3)
    orc = TOracle(k)
    seed = [orc.idx[(a1, a2, 0)] for (a1, a2) in D2] + [orc.idx[(x, a2, a3)] for (a2, a3) in D3]
    F = sorted(orc.idx[c] for c in B.faces(k))
    out = {"n": n, "k": k, "x": x, "seed_size": len(seed), "face_size": len(F), "global_lower_bound": m ** k,
           "face_extra_lower_bound": m ** k - (k - 1) * m * m + (k - 2) * m,
           "seed_blocks_met": len({tuple(t % m for t in orc.cells[i]) for i in seed}), "per_call_timeout_ms": TIMEOUT_MS}
    log(json.dumps(out))
    def save():
        json.dump(out, open(os.path.join(DATA_OUT, "exp_d_n6k3.json"), "w"), indent=1)
    for name, forced in (("exact_face_conditioned", F), ("exact_seed_conditioned", seed)):
        try:
            res = B.cegar(k, orc, forced, log=log, time_cap=1800)
        except TimeoutError:
            res = {"complete": False, "note": "z3 per-call timeout"}
        out[name] = res; save(); log(f"  {name}: {json.dumps({a: b for a, b in res.items() if a != 'witness'})}")
    try:
        S, added = C.closure_logged(k, orc, seed, log)
        out["closure_unrestricted"] = {"size": len(S), "added_before_prune": added, "seed_kept": all(s in S for s in seed),
                                       "set": [list(orc.cells[i]) for i in S], "blocks_met": len({tuple(t % m for t in orc.cells[i]) for i in S})}
    except TimeoutError:
        out["closure_unrestricted"] = {"complete": False, "note": "z3 per-call timeout"}
    save(); log(f"  closure: {json.dumps({a: b for a, b in out['closure_unrestricted'].items() if a != 'set'})}"); log("done")


if __name__ == "__main__":
    main()
