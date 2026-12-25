"""Evidence for Conjecture 1 (full readout faces never globally define an anchored member).

For random members L of F_n^(k)(0), ask Z3 for a Latin k-hypercube L' != L that agrees
with L on every readout face F_j.  A SAT answer is checked independently in Python
(Latinness, agreement on F, L' != L), so a positive result does not trust the solver.
An UNSAT answer would be a counterexample to the conjecture and is reported.
Usage: python3 conj1_faces.py n k samples seed
"""
import sys, os, itertools, random, json, time, hashlib
import z3

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_OUT = os.path.join(os.path.dirname(SCRIPTS_DIR), "data", "conj1")

def latin_squares_fixed(n, fix):  # fix='row' (row 0 identity) or 'col' (col 0 identity)
    out = []
    def rec(rows):
        if len(rows) == n:
            out.append([r[:] for r in rows]); return
        i = len(rows)
        for perm in itertools.permutations(range(n)):
            if fix == 'row' and i == 0 and list(perm) != list(range(n)): continue
            if fix == 'col' and perm[0] != i: continue
            if all(perm[j] != r[j] for r in rows for j in range(n)):
                rows.append(list(perm)); rec(rows); rows.pop()
    rec([]); return out

def build(comps, n, k):
    L = {}
    for a in itertools.product(range(n), repeat=k):
        s = comps[0][a[0]][a[1]]            # C2 with anchor x=0: row 0 is identity
        for j in range(2, k):
            s = comps[j-1][s][a[j]]          # C_j, column 0 identity
        L[a] = s
    return L

def faces(n, k, x=0):
    F = set()
    for a1 in range(n):
        for a2 in range(n):
            F.add((a1, a2) + (0,)*(k-2))
    for j in range(2, k):
        for a2 in range(n):
            for aj in range(n):
                c = [x, a2] + [0]*(k-2); c[j] = aj; F.add(tuple(c))
    return F

def is_latin(M, n, k):
    for d in range(k):
        for rest in itertools.product(range(n), repeat=k-1):
            vals = {M[rest[:d] + (t,) + rest[d:]] for t in range(n)}
            if len(vals) != n: return False
    return True

def main():
    n, k, samples, seed = map(int, sys.argv[1:5])
    C2s = latin_squares_fixed(n, 'row'); Cjs = latin_squares_fixed(n, 'col')
    rng = random.Random(seed)
    F = faces(n, k)
    cells = list(itertools.product(range(n), repeat=k))
    res = {'n': n, 'k': k, 'samples': samples, 'seed': seed, 'class_sizes': [len(C2s), len(Cjs)],
           'sat_checked': 0, 'unsat': [], 'cyclic_sampled': 0, 'times': []}
    total = len(C2s) * len(Cjs) ** (k - 2)
    if samples >= total:   # exhaustive mode
        order = list(itertools.product(range(len(C2s)), *[range(len(Cjs))] * (k - 2)))
        res['exhaustive'] = True
    else:
        seen, order = set(), []
        while len(order) < samples:
            idx = (rng.randrange(len(C2s)),) + tuple(rng.randrange(len(Cjs)) for _ in range(k-2))
            if idx not in seen: seen.add(idx); order.append(idx)
        res['exhaustive'] = False
    for idx in order:
        comps = [C2s[idx[0]]] + [Cjs[i] for i in idx[1:]]
        L = build(comps, n, k)
        cyc = all(L[a] == sum(a) % n for a in cells)
        res['cyclic_sampled'] += cyc
        X = {a: z3.Int('v' + '_'.join(map(str, a))) for a in cells}
        s = z3.Solver()
        for a in cells: s.add(X[a] >= 0, X[a] < n)
        for d in range(k):
            for rest in itertools.product(range(n), repeat=k-1):
                s.add(z3.Distinct([X[rest[:d] + (t,) + rest[d:]] for t in range(n)]))
        for a in F: s.add(X[a] == L[a])
        s.add(z3.Or([X[a] != L[a] for a in cells if a not in F]))
        t0 = time.time(); r = s.check(); res['times'].append(round(time.time() - t0, 3))
        if r == z3.sat:
            m = s.model(); M = {a: m.eval(X[a]).as_long() for a in cells}
            assert is_latin(M, n, k) and all(M[a] == L[a] for a in F) and M != L
            res['sat_checked'] += 1
        else:
            res['unsat'].append({'idx': idx, 'result': str(r)})
    res['mean_time_s'] = round(sum(res['times']) / len(res['times']), 3)
    del res['times']
    print(json.dumps(res))
    os.makedirs(DATA_OUT, exist_ok=True)
    out_path = os.path.join(DATA_OUT, f'conj1_n{n}_k{k}_s{samples}_seed{seed}.json')
    json.dump(res, open(out_path, 'w'), indent=1)

if __name__ == '__main__':
    main()
