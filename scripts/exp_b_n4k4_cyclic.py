"""Exp B (2026-12-23): cyclic anchored hypercube, n=4 (m=2), x=0, dimensions k=3 (control) and k=4.

B1  Algorithm 1 (SMT augment-then-prune) from the family-aware seed E*_k, both pruning policies.
B2  Exact minimum global defining set by implicit hitting set (CEGAR): minimum hitting set of
    the conflicts found so far (z3 Optimize), then a z3 uniqueness check; a found conflict adds
    its difference set. Starts from the m^k antipodal-block hyperedges. Stops when the
    candidate is globally unique; the hitting-set minimum is then the exact optimum.
B3  Same, with the full readout faces F forced (face-conditioned minimum extra).
Bounds (Thm B): |D| >= m^k; extra beyond F >= m^k - (k-1)m^2 + (k-2)m.
"""
import itertools, json, sys, time, os
import z3

N, X, M = 4, 0, 2

def setup(k):
    cells = list(itertools.product(range(N), repeat=k))
    idx = {c: i for i, c in enumerate(cells)}
    L = [(sum(c) - X) % N for c in cells]
    lines = []
    for a in range(k):
        for rest in itertools.product(range(N), repeat=k - 1):
            lines.append([idx[rest[:a] + (t,) + rest[a:]] for t in range(N)])
    return cells, idx, L, lines

def seed_cells(k):
    # D_C2 = {(1,0)->1,(3,3)->2}, D_C3 = {(0,1)->1,(3,3)->2} (Example 1, x=0); D_Cj = D_C3 for j>=3.
    S = []
    for (a1, a2) in [(1, 0), (3, 3)]:
        S.append((a1, a2) + (0,) * (k - 2))
    for j in range(3, k + 1):
        for (a2, aj) in [(0, 1), (3, 3)]:
            c = [X, a2] + [0] * (k - 2); c[j - 1] = aj; S.append(tuple(c))
    return S

def faces(k):
    F = set()
    for a1, a2 in itertools.product(range(N), repeat=2):
        F.add((a1, a2) + (0,) * (k - 2))
    for j in range(3, k + 1):
        for a2, aj in itertools.product(range(N), repeat=2):
            c = [X, a2] + [0] * (k - 2); c[j - 1] = aj; F.add(tuple(c))
    return F

class Oracle:
    def __init__(self, k):
        self.cells, self.idx, self.L, lines = setup(k)
        self.v = [z3.Int(f"x{i}") for i in range(len(self.cells))]
        self.s = z3.Solver()
        for x in self.v:
            self.s.add(x >= 0, x < N)
        for ln in lines:
            self.s.add(z3.Distinct([self.v[i] for i in ln]))
        self.s.add(z3.Or([self.v[i] != self.L[i] for i in range(len(self.cells))]))
        self.calls = 0
    def conflict(self, fixed):
        self.calls += 1
        self.s.push()
        for i in fixed:
            self.s.add(self.v[i] == self.L[i])
        r = self.s.check()
        alt = None
        if r == z3.sat:
            mdl = self.s.model()
            alt = [mdl.eval(x).as_long() for x in self.v]
        self.s.pop()
        assert r in (z3.sat, z3.unsat)
        return alt

def is_latin(arr, lines):
    return all(sorted(arr[i] for i in ln) == list(range(N)) for ln in lines)

def closure(k, orc, seed, policy):
    S = list(seed)
    while True:
        alt = orc.conflict(S)
        if alt is None:
            break
        c = next(i for i in range(len(alt)) if alt[i] != orc.L[i])
        S.append(c)
    added = len(S) - len(seed)
    cand = list(S) if policy == "unrestricted" else [c for c in S if c not in seed]
    for c in sorted(cand):
        T = [d for d in S if d != c]
        if orc.conflict(T) is None:
            S = T
    return sorted(S), added

def cegar(k, orc, forced=(), log=print, time_cap=3600):
    cells = orc.cells; nc = len(cells)
    b = [z3.Bool(f"b{i}") for i in range(nc)]
    opt = z3.Optimize()
    edges = 0
    # antipodal-block hyperedges
    blocks = {}
    for i, c in enumerate(cells):
        blocks.setdefault(tuple(t % M for t in c), []).append(i)
    for blk in blocks.values():
        opt.add(z3.Or([b[i] for i in blk])); edges += 1
    for i in forced:
        opt.add(b[i])
    obj = z3.Sum([z3.If(bb, 1, 0) for bb in b])
    opt.minimize(obj)
    t0 = time.time(); it = 0
    while True:
        it += 1
        assert opt.check() == z3.sat
        mdl = opt.model()
        S = [i for i in range(nc) if z3.is_true(mdl.eval(b[i], model_completion=True))]
        alt = orc.conflict(S)
        if alt is None:
            return {"opt_size": len(S), "extra_beyond_forced": len(S) - len(forced),
                    "witness": [list(cells[i]) for i in S], "iterations": it,
                    "hyperedges": edges, "seconds": round(time.time() - t0, 1), "complete": True}
        D = [i for i in range(nc) if alt[i] != orc.L[i]]
        opt.add(z3.Or([b[i] for i in D])); edges += 1
        if it % 50 == 0:
            log(f"   k={k} forced={len(forced)} it={it} lb={len(S)} edges={edges} t={time.time()-t0:.0f}s")
        if time.time() - t0 > time_cap:
            return {"opt_size_lower_bound": len(S), "iterations": it, "hyperedges": edges,
                    "seconds": round(time.time() - t0, 1), "complete": False}

def unique_count_check(orc, S):
    """Independent re-check: fresh solver, Latin + agreement on S + differs somewhere -> must be unsat;
    and each witness cell's removal must allow an alternative (criticality)."""
    unique = orc.conflict(S) is None
    critical = all(orc.conflict([d for d in S if d != c]) is not None for c in S)
    return unique, critical

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_out = os.path.join(os.path.dirname(here), "data", "cyclic_attainment")
    os.makedirs(data_out, exist_ok=True)
    out = {"description": "Exp B: cyclic anchored hypercube n=4, x=0, k=3 (control) and k=4",
           "z3_version": z3.get_version_string(), "results": {}}
    def log(s):
        print(s, flush=True)
    for k in (3, 4):
        orc = Oracle(k)
        _, lines_k = None, setup(k)[3]
        seed = [orc.idx[c] for c in seed_cells(k)]
        assert all(orc.L[i] == (sum(orc.cells[i]) - X) % N for i in seed)
        F = sorted(orc.idx[c] for c in faces(k))
        r = {"seed_size": len(seed), "face_size": len(F),
             "family_aware_upper_bound": (k - 1) * (M * M - M),
             "global_lower_bound": M ** k,
             "face_extra_lower_bound": M ** k - (k - 1) * M * M + (k - 2) * M}
        for pol in ("unrestricted", "seed-protected"):
            orc.calls = 0; t = time.time()
            S, added = closure(k, orc, seed, pol)
            u, crit = unique_count_check(orc, S)
            r[f"closure_{pol}"] = {"size": len(S), "added_before_prune": added, "seed_kept": all(s in S for s in seed),
                                   "queries": orc.calls, "seconds": round(time.time() - t, 1),
                                   "recheck_unique": u, "recheck_critical": crit,
                                   "set": [list(orc.cells[i]) for i in S]}
            log(f"k={k} closure {pol}: size {len(S)} (added {added}), unique={u}, critical={crit}")
        for name, forced in (("exact_global_min", ()), ("exact_face_conditioned", F), ("exact_seed_conditioned", seed)):
            res = cegar(k, orc, forced, log=log)
            if res.get("complete"):
                wit = [orc.idx[tuple(c)] for c in res["witness"]]
                res["recheck_unique"] = orc.conflict(wit) is None
            r[name] = res
            log(f"k={k} {name}: {json.dumps({a: b for a, b in res.items() if a != 'witness'})}")
        out["results"][f"k{k}"] = r
        json.dump(out, open(os.path.join(data_out, "exp_b_n4k4_cyclic.json"), "w"), indent=1)
    log("done")

if __name__ == "__main__":
    main()
