"""Exp C (2026-12-23): extend Exp B to (n,k) = (4,5) and (6,3).
Component seeds follow Corollary 1: Curran-van Rees set of B_n (row-shifted by x for C2), fixed line
removed, then pruned to a class-critical subset by z3 uniqueness checks inside the normalized class
(local minimality => inclusion-minimal, Lemma 1).
"""
import itertools, json, sys, os, time
import z3
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import exp_b_n4k4_cyclic as B

def cvr(n):
    m = n // 2
    return [(i, j) for i in range(m) for j in range(m - i)] + \
           [(i, j) for i in range(m + 1, n) for j in range(3 * m - i, n)]

def class_unique(n, sq, fixed, norm):
    v = [[z3.Int(f"s{i}_{j}") for j in range(n)] for i in range(n)]
    s = z3.Solver()
    for i in range(n):
        for j in range(n):
            s.add(v[i][j] >= 0, v[i][j] < n)
        s.add(z3.Distinct(v[i])); s.add(z3.Distinct([v[r][i] for r in range(n)]))
    for (i, j) in norm + list(fixed):
        s.add(v[i][j] == sq[i][j])
    s.add(z3.Or([v[i][j] != sq[i][j] for i in range(n) for j in range(n)]))
    return s.check() == z3.unsat

def component_seed(n, x, which):
    if which == 2:
        sq = [[(a1 - x + a2) % n for a2 in range(n)] for a1 in range(n)]
        D = [((i + x) % n, j) for (i, j) in cvr(n)]
        norm = [(x, j) for j in range(n)]
    else:
        sq = [[(s + a) % n for a in range(n)] for s in range(n)]
        D = cvr(n); norm = [(i, 0) for i in range(n)]
    D = [c for c in D if c not in norm]
    assert class_unique(n, sq, D, norm)
    for c in sorted(D):
        T = [d for d in D if d != c]
        if class_unique(n, sq, T, norm):
            D = T
    assert all(not class_unique(n, sq, [d for d in D if d != c], norm) for c in D)
    return sorted(D)

def closure_logged(k, orc, seed, log):
    S = list(seed); t = time.time()
    while True:
        alt = orc.conflict(S)
        if alt is None:
            break
        c = next(i for i in range(len(alt)) if alt[i] != orc.L[i]); S.append(c)
        log(f"    augment +1 -> {len(S)} ({time.time()-t:.0f}s)")
    added = len(S) - len(seed)
    for c in sorted(S):
        T = [d for d in S if d != c]
        if orc.conflict(T) is None:
            S = T
        log(f"    prune test done, size {len(S)} ({time.time()-t:.0f}s)")
    return sorted(S), added

def run(n, k, x=0, cap=1800, log=print):
    B.N, B.X, B.M = n, x, n // 2
    m = n // 2
    D2, D3 = component_seed(n, x, 2), component_seed(n, x, 3)
    def seed_cells(k):
        S = [(a1, a2) + (0,) * (k - 2) for (a1, a2) in D2]
        for j in range(3, k + 1):
            for (a2, aj) in D3:
                c = [x, a2] + [0] * (k - 2); c[j - 1] = aj; S.append(tuple(c))
        return S
    orc = B.Oracle(k)
    seed = [orc.idx[c] for c in seed_cells(k)]
    F = sorted(orc.idx[c] for c in B.faces(k))
    r = {"n": n, "k": k, "x": x, "D_C2": D2, "D_C3": D3, "seed_size": len(seed), "face_size": len(F),
         "family_aware_upper_bound": (k - 1) * (m * m - m), "global_lower_bound": m ** k,
         "face_extra_lower_bound": m ** k - (k - 1) * m * m + (k - 2) * m}
    log(f"(n,k)=({n},{k}) seed {len(seed)} (|D2|={len(D2)},|D3|={len(D3)}), bounds {r['global_lower_bound']} / +{r['face_extra_lower_bound']}")
    for name, forced in (("exact_global_min", ()), ("exact_face_conditioned", F), ("exact_seed_conditioned", seed)):
        res = B.cegar(k, orc, forced, log=log, time_cap=cap)
        if res.get("complete"):
            res["recheck_unique"] = orc.conflict([orc.idx[tuple(c)] for c in res["witness"]]) is None
        r[name] = res
        log(f"  {name}: {json.dumps({a: b for a, b in res.items() if a != 'witness'})}")
    orc.calls = 0; t = time.time()
    S, added = closure_logged(k, orc, seed, log)
    u, crit = B.unique_count_check(orc, S)
    r["closure_unrestricted"] = {"size": len(S), "added_before_prune": added, "seed_kept": all(s in S for s in seed),
                                 "queries": orc.calls, "seconds": round(time.time() - t, 1),
                                 "recheck_unique": u, "recheck_critical": crit, "set": [list(orc.cells[i]) for i in S]}
    log(f"  closure unrestricted: size {len(S)} (added {added}) unique={u} critical={crit} {time.time()-t:.0f}s")
    return r

def main():
    data_out = os.path.join(os.path.dirname(here), "data", "cyclic_attainment")
    os.makedirs(data_out, exist_ok=True)
    def log(s):
        print(s, flush=True)
    out = {"description": "Exp C: cyclic anchored hypercube, (n,k)=(4,5),(6,3)", "z3_version": z3.get_version_string(), "results": {}}
    todo = [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or [(4, 5), (6, 3)]
    tag = "_".join(f"n{n}k{k}" for n, k in todo)
    for (n, k) in todo:
        out["results"][f"n{n}k{k}"] = run(n, k, log=log)
        json.dump(out, open(os.path.join(data_out, f"exp_c_extend_{tag}.json"), "w"), indent=1)
    log("done")

if __name__ == "__main__":
    main()
