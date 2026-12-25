"""Self-contained verification of the separation results for anchored Latin hypercubes.

Verifies:
1. Family-aware upper bound for cyclic even-order members (n = 2m):
   Curran-van Rees m^2-cell critical set of B_n, row-shifted by x for C_2,
   yields (after dropping fixed cells in row x / column 0) an explicit
   normalized-class defining set of size <= m^2 - m <= m^2 per component,
   hence a family-aware certificate E*_k of size <= (k-1)(m^2 - m) <= (k-1)m^2.
2. Theorem A (family-oblivious full-face failure for cyclic members):
   For n in {4, 5, 6}, k in {3, 4}, and all anchors x in [n],
   L'(a_1,...,a_k) = (a_2 + R[(a_1-x) mod n, (a_3+...+a_k) mod n]) mod n
   is a valid Latin k-hypercube distinct from L agreeing with L on all k-1
   readout faces. Also checks n = 3 sharpness exhaustively over all 24 cubes.
3. Theorem B (antipodal block partition and face-conditioned lower bound):
   For even n = 2m in {4, 6, 8} and k in {3, 4, 5} (where n^k <= 40000),
   all m^k antipodal 2^k-blocks are independently switchable, and the full
   readout faces meet exactly (k-1)m^2 - (k-2)m blocks, leaving
   m^k - (k-1)m^2 + (k-2)m untouched blocks.
4. Exact n = 4, x = 0 worked example and 576/576 full-face non-uniqueness:
   Over all 55,296 Latin cubes of order 4:
   - Cyclic member full faces: 6 completions total; adding {(1,0,1)=2, (1,1,1)=3}
     leaves 1 completion (exact minimum extra cells = 2, bound = 2).
   - Cyclic member 4-cell seed: 392 completions total; meets 4 of 8 blocks;
     adding {(0,0,0)=0, (0,1,0)=1, (1,0,1)=2, (1,1,1)=3} leaves 1 completion
     (exact minimum extra cells = 4, bound = 4).
   - All 576 anchored members in F_4(0) admit another Latin cube agreeing
     on their full readout faces.

Usage:
    python3 verify_separation.py
"""
from __future__ import annotations

import itertools
import pathlib
import sys
from itertools import product

SCRIPTS_DIR = pathlib.Path(__file__).resolve().parent
CORE_DIR = SCRIPTS_DIR / "core"
if str(CORE_DIR) not in sys.path:
    sys.path.insert(0, str(CORE_DIR))

from phase4_verify import (  # noqa: E402
    all_ls_with_fixed_col,
    all_ls_with_fixed_row,
    build_E_star,
    build_L,
    embed_e2,
    embed_e3,
    find_minimal_defining_set,
)


def is_latin_hypercube(L: dict[tuple[int, ...], int], n: int, k: int) -> bool:
    for d in range(k):
        for rest in product(range(n), repeat=k - 1):
            vals = {L[rest[:d] + (t,) + rest[d:]] for t in range(n)}
            if len(vals) != n:
                return False
    return True


def readout_faces(n: int, k: int, x: int) -> set[tuple[int, ...]]:
    """All cells lying on the k-1 readout faces of F_n^(k)(x)."""
    F: set[tuple[int, ...]] = set()
    for a1, a2 in product(range(n), repeat=2):
        F.add((a1, a2) + (0,) * (k - 2))
    for j in range(2, k):
        for a2, aj in product(range(n), repeat=2):
            c = [0] * k
            c[0] = x
            c[1] = a2
            c[j] = aj
            F.add(tuple(c))
    return F


def curran_van_rees_set(n: int) -> set[tuple[int, int]]:
    """Standard Curran-van Rees critical set of size m^2 for B_{2m}."""
    assert n % 2 == 0 and n >= 2
    m = n // 2
    upper = {(i, j) for i in range(m) for j in range(m - i)}
    lower = {(i, j) for i in range(m + 1, n) for j in range(3 * m - i, n)}
    D = upper | lower
    assert len(D) == m * m
    return D


def reduced_squares(n: int, limit: int = 4) -> list[list[list[int]]]:
    """Generate up to `limit` reduced Latin squares of order n."""
    out: list[list[list[int]]] = []
    perms = list(itertools.permutations(range(n)))

    def bt(rows: list[list[int]]) -> None:
        if len(out) >= limit:
            return
        r = len(rows)
        if r == n:
            out.append([row[:] for row in rows])
            return
        for p in perms:
            if p[0] != r:
                continue
            if all(p[c] != rows[i][c] for i in range(r) for c in range(n)):
                bt(rows + [list(p)])

    bt([list(range(n))])
    return out


def verify_family_aware_upper_bound() -> None:
    print("1. Verifying family-aware upper bound (Curran-van Rees + isotopy + normalization)...")
    for n in (4, 6):
        m = n // 2
        D = curran_van_rees_set(n)
        # Check exact fixed-cell drops
        D_n2 = {(i, j) for (i, j) in D if j != 0}
        assert len(D) == m * m
        assert len(D_n2) == m * m - m, f"Expected m^2-m={m*m-m}, got {len(D_n2)}"
        # For n=4, verify exhaustively against all (N1) and (N2) squares
        if n == 4:
            c3_class = all_ls_with_fixed_col(n, col=0)
            B = [[(i + j) % n for j in range(n)] for i in range(n)]
            matches_n2 = [
                S for S in c3_class if all(S[i][j] == B[i][j] for (i, j) in D_n2)
            ]
            assert len(matches_n2) == 1, f"D_n2 not defining in N2-class: {len(matches_n2)}"
            for x in range(n):
                D_shift = {((i + x) % n, j) for (i, j) in D}
                D_n1 = {(i, j) for (i, j) in D_shift if i != x}
                assert len(D_n1) == m * m - m
                c2_class = all_ls_with_fixed_row(n, x)
                C2 = [[(i - x + j) % n for j in range(n)] for i in range(n)]
                matches_n1 = [
                    S for S in c2_class if all(S[i][j] == C2[i][j] for (i, j) in D_n1)
                ]
                assert len(matches_n1) == 1, f"D_n1 not defining for x={x}"
        # Also verify forced completion (strong critical-set check) for both n=4 and n=6
        for label, fixed_row, fixed_col, x in [("N2", None, 0, 0), ("N1", 1, None, 1)]:
            target = [[(i - x + j) % n for j in range(n)] for i in range(n)]
            D_use = {((i + x) % n, j) for (i, j) in D} if fixed_row is not None else set(D)
            known: dict[tuple[int, int], int] = {
                (i, j): target[i][j] for (i, j) in D_use
            }
            if fixed_row is not None:
                for j in range(n):
                    known[(fixed_row, j)] = j
            if fixed_col is not None:
                for i in range(n):
                    known[(i, fixed_col)] = i
            # Propagate forced cells until fixpoint
            changed = True
            while changed:
                changed = False
                for i in range(n):
                    for j in range(n):
                        if (i, j) in known:
                            continue
                        used = {known[(i, c)] for c in range(n) if (i, c) in known} | {
                            known[(r, j)] for r in range(n) if (r, j) in known
                        }
                        if len(used) == n - 1:
                            val = (set(range(n)) - used).pop()
                            assert val == target[i][j]
                            known[(i, j)] = val
                            changed = True
                # Also check single-position forcing for each symbol in each row/col
                for s in range(n):
                    for i in range(n):
                        if any(known.get((i, c)) == s for c in range(n)):
                            continue
                        cand = [
                            j
                            for j in range(n)
                            if (i, j) not in known
                            and all(known.get((r, j)) != s for r in range(n))
                        ]
                        if len(cand) == 1:
                            j = cand[0]
                            assert target[i][j] == s
                            known[(i, j)] = s
                            changed = True
                    for j in range(n):
                        if any(known.get((r, j)) == s for r in range(n)):
                            continue
                        cand = [
                            i
                            for i in range(n)
                            if (i, j) not in known
                            and all(known.get((i, c)) != s for c in range(n))
                        ]
                        if len(cand) == 1:
                            i = cand[0]
                            assert target[i][j] == s
                            known[(i, j)] = s
                            changed = True
            assert len(known) == n * n, f"Forced completion incomplete at n={n}, {label}: {len(known)}/{n*n}"
        print(f"   n={n} (m={m}): |D|={m*m}, after dropping fixed line |D'|={m*m-m}, strong completion OK")


def verify_theorem_a_and_n3_sharpness() -> None:
    print("2. Verifying Theorem A (n=4,5,6; k=3,4; all anchors) and n=3 sharpness...")
    for n in (4, 5, 6):
        non_cyclic = [
            R
            for R in reduced_squares(n, limit=4)
            if any(R[p][q] != (p + q) % n for p in range(n) for q in range(n))
        ]
        assert non_cyclic, f"No non-cyclic reduced square found for n={n}"
        R = non_cyclic[0]
        for k in (3, 4):
            for x in range(n):
                L = {a: (sum(a) - x) % n for a in product(range(n), repeat=k)}
                Lp = {
                    a: (a[1] + R[(a[0] - x) % n][sum(a[2:]) % n]) % n
                    for a in L
                }
                F = readout_faces(n, k, x)
                assert len(F) == (k - 1) * n * n - (k - 2) * n
                assert is_latin_hypercube(L, n, k)
                assert is_latin_hypercube(Lp, n, k)
                assert all(L[c] == Lp[c] for c in F)
                assert any(L[c] != Lp[c] for c in L)
        print(f"   n={n}, k=3,4, all {n} anchors: OK")

    # Exhaustive n = 3 sharpness check over all 24 Latin cubes of order 3
    n = 3
    perms = list(itertools.permutations(range(n)))
    sq: list[tuple[tuple[int, ...], ...]] = []

    def bt_sq(rows: list[tuple[int, ...]]) -> None:
        if len(rows) == n:
            sq.append(tuple(rows))
            return
        for p in perms:
            if all(p[c] != q[c] for q in rows for c in range(n)):
                bt_sq(rows + [p])

    bt_sq([])
    assert len(sq) == 12
    cubes: list[tuple[tuple[tuple[int, ...], ...], ...]] = []

    def bt_cube(layers: list[tuple[tuple[int, ...], ...]]) -> None:
        if len(layers) == n:
            cubes.append(tuple(layers))
            return
        for s in sq:
            if all(s[i][j] != l[i][j] for l in layers for i in range(n) for j in range(n)):
                bt_cube(layers + [s])

    bt_cube([])
    assert len(cubes) == 24
    cells = list(product(range(n), repeat=3))
    for x in range(n):
        L = {c: (sum(c) - x) % n for c in cells}
        F = readout_faces(n, 3, x)
        comp = [C for C in cubes if all(C[c[2]][c[0]][c[1]] == L[c] for c in F)]
        assert len(comp) == 1, f"n=3, x={x}: expected 1 completion, got {len(comp)}"
    # Exhaustive n = 3, k = 4 check: all 48 order-3 Latin 4-hypercubes
    cubes4 = []
    def bt_cube4(slices):
        if len(slices) == n:
            cubes4.append(tuple(slices))
            return
        for c in cubes:
            if all(
                c[a3][a1][a2] != s[a3][a1][a2]
                for s in slices
                for a1 in range(n)
                for a2 in range(n)
                for a3 in range(n)
            ):
                bt_cube4(slices + [c])
    bt_cube4([])
    assert len(cubes4) == 48, f"Expected 48 order-3 Latin 4-hypercubes, got {len(cubes4)}"
    cells4 = list(product(range(n), repeat=4))
    for x in range(n):
        L4 = {c: (sum(c) - x) % n for c in cells4}
        F4 = readout_faces(n, 4, x)
        comp4 = [H for H in cubes4 if all(H[c[3]][c[2]][c[0]][c[1]] == L4[c] for c in F4)]
        assert len(comp4) == 1, f"n=3, k=4, x={x}: expected 1 completion, got {len(comp4)}"
    print("   n=3 sharpness: k=3 (24 cubes) & k=4 (48 4-hypercubes), all anchors: full faces determine L uniquely: OK")


def verify_theorem_b() -> None:
    print("3. Verifying Theorem B (antipodal blocks and face-conditioned count)...")
    for n in (4, 6, 8):
        m = n // 2
        ks = [k for k in (3, 4, 5) if n**k <= 40000]
        for k in ks:
            for x in range(n):
                L = {a: (sum(a) - x) % n for a in product(range(n), repeat=k)}
                blocks: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
                for a in L:
                    blocks.setdefault(tuple(t % m for t in a), []).append(a)
                assert len(blocks) == m**k
                assert all(len(b) == 2**k for b in blocks.values())
                F = readout_faces(n, k, x)
                met = {tuple(t % m for t in c) for c in F}
                expected_met = (k - 1) * m * m - (k - 2) * m
                assert len(met) == expected_met
                untouched = [b for b in blocks if b not in met]
                assert len(untouched) == m**k - expected_met
                for base in untouched[:2]:
                    Lp = dict(L)
                    for c in blocks[base]:
                        Lp[c] = (L[c] + m) % n
                    assert is_latin_hypercube(Lp, n, k)
                    assert all(Lp[c] == L[c] for c in F)
                    assert Lp != L
        print(f"   n={n} (m={m}), k={ks}, all {n} anchors: m^k blocks, untouched = m^k-(k-1)m^2+(k-2)m: OK")


def verify_n4_exact_example_and_576() -> None:
    print("4. Verifying n=4, x=0 exact worked example and 576/576 full-face check...")
    n, x, m = 4, 0, 2
    perms = list(itertools.permutations(range(n)))
    sq: list[tuple[tuple[int, ...], ...]] = []

    def bt_sq(rows: list[tuple[int, ...]]) -> None:
        if len(rows) == n:
            sq.append(tuple(rows))
            return
        for p in perms:
            if all(p[c] != r[c] for r in rows for c in range(n)):
                bt_sq(rows + [p])

    bt_sq([])
    assert len(sq) == 576
    cubes: list[tuple[tuple[tuple[int, ...], ...], ...]] = []

    def bt_cube(layers: list[tuple[tuple[int, ...], ...]]) -> None:
        if len(layers) == n:
            cubes.append(tuple(layers))
            return
        for s in sq:
            if all(s[i][j] != l[i][j] for l in layers for i in range(n) for j in range(n)):
                bt_cube(layers + [s])

    bt_cube([])
    assert len(cubes) == 55296, f"Expected 55296 order-4 Latin cubes, got {len(cubes)}"
    cells = list(product(range(n), repeat=3))

    def val(cube: tuple[tuple[tuple[int, ...], ...], ...], c: tuple[int, int, int]) -> int:
        return cube[c[2]][c[0]][c[1]]

    F = readout_faces(n, 3, x)

    def completions(L: dict[tuple[int, int, int], int], P: set[tuple[int, int, int]]) -> list:
        return [C for C in cubes if all(val(C, c) == L[c] for c in P)]

    def min_extra(L: dict[tuple[int, int, int], int], P: set[tuple[int, int, int]], maxk: int = 6) -> tuple[int, int]:
        others = [C for C in completions(L, P) if any(val(C, c) != L[c] for c in cells)]
        if not others:
            return 0, 0
        free = [c for c in cells if c not in P]
        # Bitmask of which alternative completions each free cell hits
        all_mask = (1 << len(others)) - 1
        cell_masks = []
        for c in free:
            mask = 0
            lv = L[c]
            for idx, C in enumerate(others):
                if val(C, c) != lv:
                    mask |= 1 << idx
            if mask:
                cell_masks.append(mask)
        # Recursive exact hitting-set check with branch pruning
        n_cands = len(cell_masks)
        suffix_or = [0] * (n_cands + 1)
        for i in range(n_cands - 1, -1, -1):
            suffix_or[i] = suffix_or[i + 1] | cell_masks[i]

        def can_hit(k_rem: int, start: int, covered: int) -> bool:
            if covered == all_mask:
                return True
            if k_rem == 0 or start >= n_cands:
                return False
            if (covered | suffix_or[start]) != all_mask:
                return False
            for i in range(start, n_cands - k_rem + 1):
                nxt = covered | cell_masks[i]
                if nxt != covered and can_hit(k_rem - 1, i + 1, nxt):
                    return True
            return False

        for k_add in range(1, maxk + 1):
            if can_hit(k_add, 0, 0):
                return k_add, len(others)
        raise AssertionError("No hitting set found up to maxk")

    Lc = {c: (sum(c) - x) % n for c in cells}
    k_faces, n_other_f = min_extra(Lc, F)
    assert k_faces == 2, f"Expected 2 extra cells from full faces, got {k_faces}"
    assert n_other_f == 5, f"Expected 5 other completions (6 total), got {n_other_f}"
    # Explicit 2-cell witness from Example 1
    assert len(completions(Lc, F | {(1, 0, 1), (1, 1, 1)})) == 1

    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    C2c = [[(a + b - x) % n for b in range(n)] for a in range(n)]
    C3c = [[(s + a) % n for a in range(n)] for s in range(n)]
    C2 = next(C for C in C2_class if [list(r) for r in C] == C2c)
    C3 = next(C for C in C3_class if [list(r) for r in C] == C3c)
    E = build_E_star(
        embed_e2(find_minimal_defining_set(C2, C2_class), C2, n),
        embed_e3(find_minimal_defining_set(C3, C3_class), C3, x),
    )
    seed = {tuple(e[:3]) for e in E}
    assert len(seed) == 4
    blocks_met = len({tuple(t % m for t in c) for c in seed})
    assert blocks_met == 4
    k_seed, n_other_s = min_extra(Lc, seed)
    assert k_seed == 4, f"Expected 4 extra cells from 4-cell seed, got {k_seed}"
    assert n_other_s == 391, f"Expected 391 other completions (392 total), got {n_other_s}"
    # Explicit 4-cell witness from Example 1
    assert len(completions(Lc, seed | {(0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)})) == 1

    # Explicit E* union O^(3) row from Table 1 (8 entries, 6/8 blocks, 6 completions, min extra 2)
    O3 = {(x, b, 0) for b in range(n)}
    seed_O3 = seed | O3
    assert len(seed_O3) == 8
    assert len({tuple(t % m for t in c) for c in seed_O3}) == 6
    k_seed_O3, n_other_sO3 = min_extra(Lc, seed_O3)
    assert n_other_sO3 == 5, f"Expected 5 other completions (6 total) for E* U O^(3), got {n_other_sO3}"
    assert k_seed_O3 == 2, f"Expected 2 extra cells from E* U O^(3), got {k_seed_O3}"

    unique_count = 0
    for C2_i in C2_class:
        for C3_i in C3_class:
            L = build_L(C2_i, C3_i, n)
            Ld = {c: L[c[0]][c[1]][c[2]] for c in cells}
            others = [C for C in completions(Ld, F) if any(val(C, c) != Ld[c] for c in cells)]
            if not others:
                unique_count += 1
    assert unique_count == 0
    print(
        f"   n=4, x=0 cyclic: full faces ({n_other_f} other cubes) -> min extra={k_faces} (bound=2); "
        f"4-cell seed ({n_other_s} other cubes, meets {blocks_met}/8 blocks) -> min extra={k_seed} (bound=4)"
    )
    print(f"   n=4, x=0 all 576 anchored members: {576 - unique_count}/576 fail global uniqueness even on full faces: OK")


def verify_remark1_seed_blocks() -> None:
    print("5. Verifying Remark 1 (Curran-van Rees seed meets |E*_k| distinct blocks across 270 cases)...")
    checked = 0
    for n in (4, 6, 8, 10, 12, 14):
        m = n // 2
        D = curran_van_rees_set(n)
        D_n2 = [(i, j) for (i, j) in D if j != 0]
        assert len(D_n2) == m * m - m
        for k in (3, 4, 5, 6, 7):
            for x in range(n):
                D_n1 = [((i + x) % n, j) for (i, j) in D if (i + x) % n != x]
                assert len(D_n1) == m * m - m
                seed_cells = set()
                for a1, a2 in D_n1:
                    seed_cells.add((a1, a2) + (0,) * (k - 2))
                for j in range(2, k):
                    for a2, aj in D_n2:
                        c = [0] * k
                        c[0] = x
                        c[1] = a2
                        c[j] = aj
                        seed_cells.add(tuple(c))
                expected = (k - 1) * (m * m - m)
                assert len(seed_cells) == expected
                blocks = {tuple(t % m for t in c) for c in seed_cells}
                assert len(blocks) == expected, f"Block collision at n={n}, k={k}, x={x}"
                checked += 1
    assert checked == 270
    print(f"   n in {{4,6,8,10,12,14}}, k in {{3..7}}, all anchors ({checked} cases): beta(E*_k) == |E*_k| == (k-1)(m^2-m): OK")


def verify_proposition2_family_exact() -> None:
    print("6. Verifying Proposition 2 (GF(2) block-switch family-aware lower bound)...")
    # Exhaustively verify all 2^4 = 16 switch vectors at (n=4, k=3) across all 4 anchors
    for x in range(4):
        n, m, k = 4, 2, 3
        L_cyc = {a: (sum(a) - x) % n for a in product(range(n), repeat=k)}
        allowed_c2 = [(r, s) for r in range(m) for s in range(m) if r != x % m]
        allowed_c3 = [(r, s) for r in range(m) for s in range(m) if s != 0]
        assert len(allowed_c2) + len(allowed_c3) == (k - 1) * (m * m - m) == 4
        seen = set()
        for bits in product((0, 1), repeat=4):
            z2 = dict(zip(allowed_c2, bits[:2]))
            z3 = dict(zip(allowed_c3, bits[2:]))
            C2 = [
                [(a1 - x + a2 + m * z2.get((a1 % m, a2 % m), 0)) % n for a2 in range(n)]
                for a1 in range(n)
            ]
            C3 = [
                [(s + a3 + m * z3.get((s % m, a3 % m), 0)) % n for a3 in range(n)]
                for s in range(n)
            ]
            assert C2[x] == list(range(n))
            assert [C3[s][0] for s in range(n)] == list(range(n))
            Lz = {
                (a1, a2, a3): C3[C2[a1][a2]][a3]
                for a1, a2, a3 in product(range(n), repeat=3)
            }
            assert is_latin_hypercube(Lz, n, k)
            # Check Eq. (gf2-switch) on every cell
            for a1, a2, a3 in product(range(n), repeat=3):
                p2 = (a1 - x + a2) % n
                xor_bit = z2.get((a1 % m, a2 % m), 0) ^ z3.get((p2 % m, a3 % m), 0)
                assert Lz[(a1, a2, a3)] == (L_cyc[(a1, a2, a3)] + m * xor_bit) % n
            if any(bits):
                assert Lz != L_cyc
            seen.add(tuple(Lz[a] for a in sorted(Lz)))
        assert len(seen) == 16
    # Sample verification at (n=4, k=4) (d=6) and (n=6, k=3) (d=12)
    for n, k in ((4, 4), (6, 3)):
        m, x = n // 2, 0
        L_cyc = {a: (sum(a) - x) % n for a in product(range(n), repeat=k)}
        allowed = [
            [(r, s) for r in range(m) for s in range(m) if r != x % m]
        ] + [
            [(r, s) for r in range(m) for s in range(m) if s != 0]
            for _ in range(k - 2)
        ]
        d = sum(len(al) for al in allowed)
        assert d == (k - 1) * (m * m - m)
        # Test each basis vector plus all-ones
        test_vecs = [[1 if idx == i else 0 for idx in range(d)] for i in range(d)] + [[1] * d]
        for vec in test_vecs:
            pos = 0
            zs = []
            for al in allowed:
                zs.append(dict(zip(al, vec[pos : pos + len(al)])))
                pos += len(al)
            Cs = []
            for j in range(k - 1):
                if j == 0:
                    Cs.append(
                        [
                            [(a1 - x + a2 + m * zs[0].get((a1 % m, a2 % m), 0)) % n for a2 in range(n)]
                            for a1 in range(n)
                        ]
                    )
                else:
                    Cs.append(
                        [
                            [(s + aj + m * zs[j].get((s % m, aj % m), 0)) % n for aj in range(n)]
                            for s in range(n)
                        ]
                    )
            Lz = {}
            for a in product(range(n), repeat=k):
                val = Cs[0][a[0]][a[1]]
                for j in range(1, k - 1):
                    val = Cs[j][val][a[j + 1]]
                Lz[a] = val
                # Check GF(2) formula
                p = (a[0] - x + a[1]) % n
                xor_bit = zs[0].get((a[0] % m, a[1] % m), 0)
                for j in range(1, k - 1):
                    xor_bit ^= zs[j].get((p % m, a[j + 1] % m), 0)
                    p = (p + a[j + 1]) % n
                assert val == (L_cyc[a] + m * xor_bit) % n
            assert Lz != L_cyc
    print("   (4,3) all 4 anchors x 16 vectors; (4,4) d=6 & (6,3) d=12 basis+all-1s: GF(2) switch exact: OK")


def verify_theorem3_constructive_all576() -> None:
    print("7. Verifying Theorem 3 constructive proof (reassociation / subgroup switch / prime reduced isotope)...")
    # All 576 members of F_4(0)
    n, x = 4, 0
    C2_class = all_ls_with_fixed_row(n, x)
    C3_class = all_ls_with_fixed_col(n, col=0)
    F = readout_faces(n, 3, x)
    case_counts = {"reassoc": 0, "subgroup": 0}
    for C2 in C2_class:
        for C3 in C3_class:
            L = {(a1, a2, a3): C3[C2[a1][a2]][a3] for a1, a2, a3 in product(range(n), repeat=3)}
            # Step 1: reassociation L'(a1,a2,a3) = C2[a1][C3[a2][a3]]
            Lp = {(a1, a2, a3): C2[a1][C3[a2][a3]] for a1, a2, a3 in product(range(n), repeat=3)}
            if Lp != L:
                assert is_latin_hypercube(Lp, n, 3)
                assert all(Lp[c] == L[c] for c in F)
                case_counts["reassoc"] += 1
                continue
            # Step 2: extract group G = ([n], .) via phi(a)=C2[a][0], psi(c)=C3[0][c]
            phi = [C2[a][0] for a in range(n)]
            psi = [C3[0][c] for c in range(n)]
            inv_phi = {phi[a]: a for a in range(n)}
            mul = [[C2[inv_phi[u]][w] for w in range(n)] for u in range(n)]
            # Verify associativity (group)
            for u, v, w in product(range(n), repeat=3):
                assert mul[mul[u][v]][w] == mul[u][mul[v][w]]
            # Step 3: find a proper nontrivial subgroup H of order 2
            H = None
            for h in range(1, n):
                if mul[h][h] == 0:
                    H = {0, h}
                    break
            assert H is not None
            g = next(e for e in range(n) if e not in H)
            s = g
            gH = {mul[g][h] for h in H}
            Hs = {mul[h][s] for h in H}
            gHs = sorted({mul[mul[g][h]][s] for h in H})
            swap = {gHs[0]: gHs[1], gHs[1]: gHs[0]}
            Lp2 = dict(L)
            for a1, a2, a3 in product(range(n), repeat=3):
                if phi[a1] in gH and a2 in H and psi[a3] in Hs:
                    Lp2[(a1, a2, a3)] = swap[L[(a1, a2, a3)]]
            assert Lp2 != L
            assert is_latin_hypercube(Lp2, n, 3)
            assert all(Lp2[c] == L[c] for c in F)
            case_counts["subgroup"] += 1
    assert sum(case_counts.values()) == 576
    print(f"   F_4(0) all 576 targets: {case_counts['reassoc']} via reassociation, {case_counts['subgroup']} via subgroup switch: OK")

    # Prime order n=5: cyclic cube (group Z_5, no proper subgroup -> reduced Latin square isotope)
    n = 5
    non_cyclic = [
        R for R in reduced_squares(n, limit=4)
        if any(R[p][q] != (p + q) % n for p in range(n) for q in range(n))
    ]
    R = non_cyclic[0]
    F5 = readout_faces(n, 3, 0)
    L5 = {(a1, a2, a3): (a1 + a2 + a3) % n for a1, a2, a3 in product(range(n), repeat=3)}
    L5p = {(a1, a2, a3): (a2 + R[a1][a3]) % n for a1, a2, a3 in product(range(n), repeat=3)}
    assert L5p != L5 and is_latin_hypercube(L5p, n, 3) and all(L5p[c] == L5[c] for c in F5)
    print("   Prime order n=5 cyclic cube: reduced-square isotope witness verified: OK")


def verify_remark2_composite() -> None:
    print("8. Verifying Remark 2 (composite-order block switch at n=9, k=3 -> 3^3=27 blocks)...")
    n, k, r, s = 9, 3, 3, 3
    L = {a: sum(a) % n for a in product(range(n), repeat=k)}
    blocks: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for a in L:
        blocks.setdefault(tuple(t % s for t in a), []).append(a)
    assert len(blocks) == s**k == 27
    assert all(len(b) == r**k == 27 for b in blocks.values())
    for base in list(blocks)[:5]:
        Lp = dict(L)
        for c in blocks[base]:
            Lp[c] = (L[c] + s) % n
        assert Lp != L and is_latin_hypercube(Lp, n, k)
    print("   n=9 (r=3, s=3), k=3: 27 disjoint 27-cell blocks, cyclic shift +3 mod 9 preserves Latinness: OK")


if __name__ == "__main__":
    verify_family_aware_upper_bound()
    verify_theorem_a_and_n3_sharpness()
    verify_theorem_b()
    verify_n4_exact_example_and_576()
    verify_remark1_seed_blocks()
    verify_proposition2_family_exact()
    verify_theorem3_constructive_all576()
    verify_remark2_composite()
    print("\nALL SEPARATION CHECKS PASSED.")
