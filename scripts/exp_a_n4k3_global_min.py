"""Exp A: exact minimum global defining set for every target in F_4(0), k=3 (Section 6.2).

For each of the 576 anchored members L (x=0), every other order-4 Latin cube L' gives a
hyperedge D(L') = {c : L'_c != L_c}. A filling defines L globally iff its support hits every
hyperedge, so the minimum global defining set size is the minimum hitting set of the
inclusion-minimal hyperedges. Solved with Z3 Optimize; independently re-checked by
(i) brute-force completion count on all 55,296 cubes (= 1) and (ii) a greedy packing of pairwise-disjoint
hyperedges; when the packing reaches opt, the lower bound is certified without Z3.
"""
import itertools, json, sys, time, os, multiprocessing as mp
import numpy as np
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
CORE_DIR = os.path.join(SCRIPTS_DIR, "core")
DATA_OUT = os.path.join(os.path.dirname(SCRIPTS_DIR), "data", "n4_global_min")
sys.path.insert(0, CORE_DIR)
from phase4_verify import (all_ls_with_fixed_row, all_ls_with_fixed_col, build_L,
                           find_minimal_defining_set, embed_e2, embed_e3, build_E_star)
import z3

N, X = 4, 0
CELLS = list(itertools.product(range(N), repeat=3))  # index = a1*16+a2*4+a3

def enumerate_cubes():
    perms = list(itertools.permutations(range(N)))
    sq = []
    def bt(rows):
        if len(rows) == N:
            sq.append(tuple(rows)); return
        for p in perms:
            if all(p[c] != r[c] for r in rows for c in range(N)):
                bt(rows + [p])
    bt([])
    cubes = []
    def btc(layers):  # layers indexed by a3; layer[a1][a2]
        if len(layers) == N:
            cubes.append([layers[a3][a1][a2] for (a1, a2, a3) in CELLS]); return
        for s in sq:
            if all(s[i][j] != l[i][j] for l in layers for i in range(N) for j in range(N)):
                btc(layers + [s])
    btc([])
    return np.array(cubes, dtype=np.uint8)

CUBES = None

def masks_of(diff_bool):
    w = (1 << np.arange(64, dtype=np.uint64)).astype(np.uint64)
    return (diff_bool.astype(np.uint64) * w).sum(axis=1, dtype=np.uint64)

def minimal_edges(masks):
    pc = np.array([bin(int(m)).count("1") for m in masks])
    order = np.argsort(pc, kind="stable")
    kept = np.zeros(0, dtype=np.uint64)
    for i in order:
        m = masks[i]
        if kept.size and np.any((kept & m) == kept):
            continue
        kept = np.append(kept, m)
    return [int(k) for k in kept]

def bits(m):
    return [i for i in range(64) if (m >> i) & 1]

def opt_hitting(edges):
    o = z3.Optimize()
    v = [z3.Bool(f"c{i}") for i in range(64)]
    for e in edges:
        o.add(z3.Or([v[i] for i in bits(e)]))
    o.minimize(z3.Sum([z3.If(b, 1, 0) for b in v]))
    assert o.check() == z3.sat
    mdl = o.model()
    return [i for i in range(64) if z3.is_true(mdl.eval(v[i], model_completion=True))]

def packing_lower_bound(edges, restarts=300):
    """Independent lower bound: pairwise-disjoint hyperedges each need their own cell."""
    import random
    es = sorted(edges, key=lambda e: bin(e).count("1"))
    best = 0
    for r in range(restarts):
        rng = random.Random(r)
        order = es if r == 0 else sorted(es, key=lambda e: (bin(e).count("1"), rng.random()))
        used = cnt = 0
        for e in order:
            if e & used == 0:
                used |= e; cnt += 1
        best = max(best, cnt)
    return best

def work(job):
    idx, target_list, seed_cells = job
    t = np.array(target_list, dtype=np.uint8)
    diff = CUBES != t
    nd = diff.sum(axis=1)
    others = diff[nd > 0]
    assert others.shape[0] == CUBES.shape[0] - 1
    edges = minimal_edges(masks_of(others))
    S = opt_hitting(edges)
    opt = len(S)
    # independent checks
    comp = np.all(CUBES[:, S] == t[S], axis=1).sum()
    pack = packing_lower_bound(edges)
    # seed-conditioned exact minimum (seed forced)
    seed_idx = [a1 * 16 + a2 * 4 + a3 for (a1, a2, a3) in seed_cells]
    o = z3.Optimize(); v = [z3.Bool(f"c{i}") for i in range(64)]
    for e in edges:
        o.add(z3.Or([v[i] for i in bits(e)]))
    for i in seed_idx:
        o.add(v[i])
    o.minimize(z3.Sum([z3.If(b, 1, 0) for b in v])); o.check()
    seeded_opt = sum(1 for i in range(64) if z3.is_true(o.model().eval(v[i], model_completion=True)))
    edge_sizes = sorted(bin(e).count("1") for e in edges)
    return {"idx": idx, "global_min": opt, "witness": [list(CELLS[i]) for i in S],
            "witness_completions": int(comp), "packing_lower_bound": pack, "lower_bound_certified": pack == opt,
            "seed_size": len(seed_idx), "seed_conditioned_min": seeded_opt,
            "n_minimal_edges": len(edges), "min_edge_size": edge_sizes[0]}

def main():
    global CUBES
    t0 = time.time()
    CUBES = enumerate_cubes()
    assert CUBES.shape == (55296, 64)
    C2c = all_ls_with_fixed_row(N, X); C3c = all_ls_with_fixed_col(N, col=0)
    jobs = []
    for i2, C2 in enumerate(C2c):
        D2 = find_minimal_defining_set(C2, C2c)
        for i3, C3 in enumerate(C3c):
            D3 = find_minimal_defining_set(C3, C3c)
            L = build_L(C2, C3, N)
            E = build_E_star(embed_e2(D2, C2, N), embed_e3(D3, C3, X))
            tl = [L[a1][a2][a3] for (a1, a2, a3) in CELLS]
            cyc = all(L[a1][a2][a3] == (a1 + a2 + a3 - X) % N for (a1, a2, a3) in CELLS)
            jobs.append(((i2, i3, cyc), tl, [tuple(e[:3]) for e in E]))
    print(f"enumerated {len(CUBES)} cubes, {len(jobs)} targets in {time.time()-t0:.1f}s", flush=True)
    with mp.get_context("fork").Pool(12) as pool:
        res = pool.map(work, jobs, chunksize=4)
    out = {"description": "Exact minimum global defining set for every L in F_4(0), k=3 (Exp A, 2026-12-23)",
           "z3_version": z3.get_version_string(), "python": sys.version.split()[0],
           "wall_seconds": round(time.time() - t0, 1), "results": res}
    os.makedirs(DATA_OUT, exist_ok=True)
    json.dump(out, open(os.path.join(DATA_OUT, "exp_a_n4k3_global_min.json"), "w"), indent=1)
    print("done", out["wall_seconds"], flush=True)

if __name__ == "__main__":
    main()
