"""Proof-checked uniqueness for defining sets of Latin k-hypercubes.

For a target L (checked Latin here) and a set S of its cells, uniqueness of the
completion of L|S is the UNSAT question

    "is there a Latin k-hypercube L' that agrees with L on S and differs somewhere?"

encoded as CNF with one Boolean x[c,s] per cell c and symbol s:
    (A) cell at-least-one       OR_s x[c,s]
    (B) cell at-most-one        -x[c,s] OR -x[c,t]          (s < t)
    (C) line covers each symbol OR_{c in line} x[c,s]       (every line, every s)
    (D) fixed cells             x[c,L(c)]                   (c in S)
    (E) difference              OR_{c not in S} -x[c,L(c)]
(A)+(B)+(C) say exactly "Latin": a line has n cells with one symbol each and all
n symbols appear, so each appears once.  No clause is stronger than Latinness,
so a false UNSAT can only come from an encoder bug; check_clauses_hold_on_target
therefore evaluates every clause of (A)-(D) on L itself before solving.

UNSAT answers are produced by CaDiCaL with a proof and accepted only if BOTH
independent checkers accept it: drat-trim on the DRAT proof ("s VERIFIED") and
lrat-check on an LRAT proof ("c VERIFIED").  SAT answers are accepted only after
the decoded model is re-checked in Python (Latin, agrees on S, differs from L).
"""
import itertools
import os
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def _resolve_tool(name):
    env_dir = os.environ.get("PROOFCHECK_BIN_DIR")
    if env_dir:
        cand = os.path.join(env_dir, name)
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    local = os.path.join(HERE, "bin", name)
    if os.path.isfile(local) and os.access(local, os.X_OK):
        return local
    found = shutil.which(name)
    if found:
        return found
    return local


CADICAL, DRATTRIM, LRATCHECK = (_resolve_tool(b) for b in ("cadical", "drat-trim", "lrat-check"))


class RejectedInput(Exception):
    """Target not Latin, or fixed cells disagree with the target."""


def cells(n, k):
    return list(itertools.product(range(n), repeat=k))


def lines(n, k):
    for d in range(k):
        for rest in itertools.product(range(n), repeat=k - 1):
            yield [rest[:d] + (t,) + rest[d:] for t in range(n)]


def is_latin(L, n, k):
    return all(sorted(L[c] for c in line) == list(range(n)) for line in lines(n, k)) and \
        all(0 <= L[c] < n for c in cells(n, k))


class Encoding:
    def __init__(self, n, k):
        self.n, self.k = n, k
        self.index = {c: i for i, c in enumerate(cells(n, k))}
        self.nvars = len(self.index) * n

    def var(self, c, s):
        return self.index[c] * self.n + s + 1

    def base(self):
        n, cl = self.n, []
        for c in self.index:
            cl.append([self.var(c, s) for s in range(n)])                          # (A)
            for s, t in itertools.combinations(range(n), 2):
                cl.append([-self.var(c, s), -self.var(c, t)])                       # (B)
        for line in lines(n, self.k):
            for s in range(n):
                cl.append([self.var(c, s) for c in line])                          # (C)
        return cl

    def uniqueness(self, L, S):
        fixed = [[self.var(c, L[c])] for c in S]                                  # (D)
        diff = [[-self.var(c, L[c]) for c in self.index if c not in S]]           # (E)
        return self.base() + fixed, diff

    def assignment(self, M):
        return {self.var(c, s): (M[c] == s) for c in self.index for s in range(self.n)}

    def decode(self, true_vars):
        M = {}
        for c in self.index:
            vals = [s for s in range(self.n) if self.var(c, s) in true_vars]
            if len(vals) != 1:
                return None
            M[c] = vals[0]
        return M


def check_clauses_hold_on_target(enc, clauses, L):
    """Every clause of (A)-(D) must be true on L; an over-constrained encoder fails here."""
    a = enc.assignment(L)
    bad = [cl for cl in clauses if not any(a[abs(l)] == (l > 0) for l in cl)]
    return bad


def write_cnf(path, nvars, clauses):
    with open(path, "w") as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl)) + " 0\n")


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def check_drat(cnf, proof):
    rc, out = run([DRATTRIM, cnf, proof])
    return any(line.strip() == "s VERIFIED" for line in out.splitlines())


def check_lrat(cnf, proof):
    rc, out = run([LRATCHECK, cnf, proof])
    lines_ = [line.strip() for line in out.splitlines()]
    return "c VERIFIED" in lines_ and "c NOT VERIFIED" not in lines_


def decide(n, k, L, S, workdir=None, tamper=None, extra_clauses=()):
    """Return a dict with verdict 'UNIQUE' (proof-checked twice), 'NOT_UNIQUE'
    (model re-checked), or 'REJECTED'/'ERROR' with a reason.
    tamper: optional callable(kind, path) used only by the contamination tests."""
    S = set(map(tuple, S))
    if not is_latin(L, n, k):
        raise RejectedInput("target is not a Latin hypercube")
    enc = Encoding(n, k)
    base, diff = enc.uniqueness(L, S)
    base = base + [list(c) for c in extra_clauses]
    bad = check_clauses_hold_on_target(enc, base, L)
    if bad:
        return {"verdict": "REJECTED", "reason": f"{len(bad)} clause(s) false on the target (encoder over-constrains)"}
    clauses = base + diff
    own = workdir is None
    wd = tempfile.mkdtemp() if own else workdir
    cnf = os.path.join(wd, "f.cnf"); drat = os.path.join(wd, "f.drat"); lrat = os.path.join(wd, "f.lrat")
    write_cnf(cnf, enc.nvars, clauses)
    if tamper:
        tamper("cnf", cnf)
    rc, out = run([CADICAL, "-q", cnf, drat])
    if rc == 10:
        true_vars = {int(t) for line in out.splitlines() if line.startswith("v ")
                     for t in line[2:].split() if int(t) > 0}
        M = enc.decode(true_vars)
        if M is None or not is_latin(M, n, k):
            return {"verdict": "ERROR", "reason": "SAT model is not a Latin hypercube"}
        if any(M[c] != L[c] for c in S):
            return {"verdict": "ERROR", "reason": "SAT model disagrees on S"}
        if M == L:
            return {"verdict": "ERROR", "reason": "SAT model equals the target"}
        return {"verdict": "NOT_UNIQUE", "model": M}
    if rc != 20:
        return {"verdict": "ERROR", "reason": f"cadical exit {rc}"}
    run([CADICAL, "-q", "--lrat", "--no-binary", cnf, lrat])
    if tamper:
        tamper("drat", drat)
        tamper("lrat", lrat)
    d_ok, l_ok = check_drat(cnf, drat), check_lrat(cnf, lrat)
    sizes = (os.path.getsize(drat), os.path.getsize(lrat))
    if own:
        for p in (cnf, drat, lrat):
            os.remove(p)
        os.rmdir(wd)
    if d_ok and l_ok:
        return {"verdict": "UNIQUE", "proof_bytes": sizes}
    return {"verdict": "ERROR", "reason": f"proof rejected (drat-trim ok={d_ok}, lrat-check ok={l_ok})"}
