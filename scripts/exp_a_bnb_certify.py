"""Certify Exp A lower bounds without z3: for each target whose packing bound is below its optimum,
show by exhaustive branch-and-bound (pure Python bitmasks) that no hitting set of size opt-1 exists."""
import json, os, sys, time, multiprocessing as mp
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
DATA_DIR = os.path.join(os.path.dirname(here), "data", "n4_global_min")
import exp_a_n4k3_global_min as A

def exists_hitting(edges, k):
    def rec(k, chosen, forbidden, edges):
        # edges: list of masks still unhit, with forbidden cells already removed
        if not edges:
            return True
        if k == 0:
            return False
        e = min(edges, key=lambda z: bin(z).count("1"))
        if e == 0:
            return False
        cand = [i for i in range(64) if (e >> i) & 1]
        forb = 0
        for c in cand:
            bit = 1 << c
            rest = []
            ok = True
            for z in edges:
                if z & bit:
                    continue
                z2 = z & ~forb
                if z2 == 0:
                    ok = False; break
                rest.append(z2)
            if ok and rec(k - 1, chosen | bit, forbidden | forb, rest):
                return True
            forb |= bit
        return False
    return rec(k, 0, 0, list(edges))

def work(job):
    idx, tl, opt = job
    t = np.array(tl, dtype=np.uint8)
    diff = A.CUBES != t
    edges = A.minimal_edges(A.masks_of(diff[diff.sum(axis=1) > 0]))
    t0 = time.time()
    ok = not exists_hitting(edges, opt - 1)
    return {"idx": idx, "opt": opt, "no_hitting_set_of_size_opt_minus_1": ok, "seconds": round(time.time() - t0, 1)}

def main():
    A.CUBES = A.enumerate_cubes()
    res = json.load(open(os.path.join(DATA_DIR, "exp_a_n4k3_global_min.json")))["results"]
    from phase4_verify import all_ls_with_fixed_row, all_ls_with_fixed_col, build_L
    C2c = all_ls_with_fixed_row(4, 0); C3c = all_ls_with_fixed_col(4, col=0)
    jobs = []
    for r in res:
        if r["lower_bound_certified"]:
            continue
        i2, i3, _ = r["idx"]
        L = build_L(C2c[i2], C3c[i3], 4)
        jobs.append((r["idx"], [L[a1][a2][a3] for (a1, a2, a3) in A.CELLS], r["global_min"]))
    jobs.sort(key=lambda j: j[2])
    print(f"certifying {len(jobs)} targets", flush=True)
    t0 = time.time()
    with mp.get_context("fork").Pool(12) as pool:
        out = []
        for i, r in enumerate(pool.imap_unordered(work, jobs)):
            out.append(r)
            if (i + 1) % 24 == 0:
                print(f"  {i+1}/{len(jobs)} done, {time.time()-t0:.0f}s, all ok so far: {all(x['no_hitting_set_of_size_opt_minus_1'] for x in out)}", flush=True)
    json.dump({"description": "Pure-Python B&B certification of Exp A lower bounds not certified by packing",
               "wall_seconds": round(time.time() - t0, 1), "results": out},
              open(os.path.join(DATA_DIR, "exp_a_bnb_certify.json"), "w"), indent=1)
    print("done", all(x["no_hitting_set_of_size_opt_minus_1"] for x in out), round(time.time() - t0, 1), flush=True)

if __name__ == "__main__":
    main()
