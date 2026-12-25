"""Verify every reported number in Tables 1, 2, 3 and Section 6.2 directly from data/.

Standard library only; runs in under 2 seconds.

Usage:
    python3 scripts/verify_tables.py
"""
from __future__ import annotations

import json
import math
import pathlib
import statistics

REPO = pathlib.Path(__file__).resolve().parent.parent
DATA = REPO / "data"


def load(rel: str):
    return json.loads((DATA / rel).read_text())


def check_table2_cyclic_attainment() -> None:
    print("=== Table 2 (Sec. 4.3) and cyclic closure (Sec. 6.2): (4,3), (4,4), (4,5), (6,3) ===")
    b = load("cyclic_attainment/exp_b_n4k4_cyclic.json")["results"]
    c = load("cyclic_attainment/exp_c_extend_n4k5.json")["results"]["n4k5"]
    d = load("cyclic_attainment/exp_d_n6k3.json")
    oh = load("cyclic_attainment/recheck_onehot.json")

    rows = [
        ("(4,3)", b["k3"], 4, 8, 28, 2, 4, 8, True),
        ("(4,4)", b["k4"], 6, 16, 40, 8, 10, 16, True),
        ("(4,5)", c, 8, 32, 52, 22, 24, 32, True),
        ("(6,3)", d, 12, 27, 66, 12, 15, 30, False),
    ]
    for label, r, seed_sz, mk, f_sz, f_ex, s_ex, alg1_sz, kept in rows:
        assert r["seed_size"] == seed_sz
        assert r["face_size"] == f_sz
        assert r["global_lower_bound"] == mk
        assert r["face_extra_lower_bound"] == f_ex
        if "exact_global_min" in r and r["exact_global_min"].get("complete", True):
            assert r["exact_global_min"]["opt_size"] == mk
        assert r["exact_face_conditioned"]["extra_beyond_forced"] == f_ex
        assert r["exact_seed_conditioned"]["extra_beyond_forced"] == s_ex
        assert r["exact_seed_conditioned"]["opt_size"] == mk
        assert r["closure_unrestricted"]["size"] == alg1_sz
        assert r["closure_unrestricted"]["seed_kept"] is kept
        print(
            f"  {label}: m^k={mk} (attained), |F|={f_sz} (+{f_ex}), "
            f"|E*_k|={seed_sz} (+{s_ex}), Alg1={alg1_sz} (seed_kept={kept}) OK"
        )
    assert round(c["closure_unrestricted"]["seconds"]) == 1067
    assert len(oh) == 15
    assert all(v["onehot_unique"] and v["blocks_met"] == v["blocks_total"] for v in oh.values())
    print(f"  One-hot independent recheck: {len(oh)}/{len(oh)} witnesses unique & meet all m^k blocks OK")


def check_table3a_exact_and_n5_summary() -> None:
    print("\n=== Table 3(a): Exact (n=3,4) and SMT-assisted (n=5) closure ===")
    for n, x, expected_n, e_min, e_max, e_mean, a_min, a_max, a_mean, f_min, f_max, f_mean, c_min, c_max in [
        (3, 0, 4, 2, 2, 2.00, 1, 1, 1.00, 3, 3, 3.00, 1, 3),
        (3, 1, 4, 2, 2, 2.00, 1, 1, 1.00, 3, 3, 3.00, 1, 3),
        (4, 0, 576, 4, 6, 4.50, 2, 4, 2.84, 6, 10, 7.34, 7, 391),
    ]:
        recs = load(f"exact_closure/n{n}_x{x}_exact_closure.json")
        assert len(recs) == expected_n
        assert all(r["level3_ok"] and r["level4_ok"] for r in recs)
        es = [r["E_star_size"] for r in recs]
        ad = [r["added_size"] for r in recs]
        fn = [r["E_aug_size"] for r in recs]
        cf = [r["n_conflicts"] for r in recs]
        assert (min(es), max(es), round(statistics.mean(es), 2)) == (e_min, e_max, e_mean)
        assert (min(ad), max(ad), round(statistics.mean(ad), 2)) == (a_min, a_max, a_mean)
        assert (min(fn), max(fn), round(statistics.mean(fn), 2)) == (f_min, f_max, f_mean)
        assert (min(cf), max(cf)) == (c_min, c_max)
        print(
            f"  n={n}, x={x} ({expected_n} exact): |E*|={e_min}..{e_max} ({e_mean:.2f}), "
            f"added={a_min}..{a_max} ({a_mean:.2f}), |E**|={f_min}..{f_max} ({f_mean:.2f}), "
            f"conflicts={c_min}..{c_max} OK"
        )

    s5 = load("n5_closure_1000_summary.json")
    assert s5["sample_size"] == 1000
    assert (s5["e_star_min"], s5["e_star_max"], round(s5["e_star_mean"], 2)) == (8, 12, 9.88)
    assert (s5["added_min"], s5["added_max"], round(s5["added_mean"], 2)) == (2, 11, 5.95)
    assert (s5["unrestricted_min"], s5["unrestricted_max"], round(s5["unrestricted_mean"], 2)) == (11, 17, 13.39)
    assert (s5["protected_min"], s5["protected_max"], round(s5["protected_mean"], 2)) == (12, 18, 13.98)
    assert round(s5["unrestricted_sd"], 3) == 0.905  # unrounded 0.904952 -> 0.90 (checked from full 1,000 below)
    assert round(s5["protected_sd"], 2) == 1.00
    assert round(s5["unrestricted_ci95_halfwidth"], 2) == 0.06
    assert round(s5["protected_ci95_halfwidth"], 2) == 0.06
    assert round(s5["mean_seeded_queries_all1000"], 2) == 22.79
    assert s5["e_star_preserved_unrestricted"] == 317
    assert s5["diff_final_sets"] == 683
    assert s5["diff_final_sizes"] == 520
    assert (s5["u_smaller_than_p"], s5["p_smaller_than_u"]) == (493, 27)
    print(
        f"  n=5, x=0 (1000 SMT): |E**_u|={s5['unrestricted_mean']:.2f}+/-{s5['unrestricted_ci95_halfwidth']:.2f}, "
        f"|E**_p|={s5['protected_mean']:.2f}+/-{s5['protected_ci95_halfwidth']:.2f}, "
        f"queries={s5['mean_seeded_queries_all1000']:.2f}, preserved=317/1000, diff_sets=683, diff_sizes=520 OK"
    )


def check_sec62_n4_optimality_gap() -> None:
    print("\n=== Section 6.2: True global optima for all 576 n=4 targets ===")
    ga = load("n4_global_min/exp_a_n4k3_global_min.json")["results"]
    bnb = load("n4_global_min/exp_a_bnb_certify.json")["results"]
    ex4 = load("exact_closure/n4_x0_exact_closure.json")
    b4 = load("baselines/n4_baseline_all576.json")["results"]

    assert len(ga) == 576 and len(ex4) == 576 and len(b4) == 576
    opts = [r["global_min"] for r in ga]
    assert opts.count(6) == 216
    assert opts.count(8) == 324
    assert opts.count(9) == 36
    assert round(statistics.mean(opts), 2) == 7.31

    packed = sum(1 for r in ga if r["lower_bound_certified"])
    assert packed == 324
    assert len(bnb) == 252
    assert all(r["no_hitting_set_of_size_opt_minus_1"] for r in bnb)
    assert all(r["witness_completions"] == 1 for r in ga)

    seeded_opt = sum(1 for a, e in zip(ga, ex4) if e["E_aug_size"] == a["global_min"])
    seeded_plus1 = sum(1 for a, e in zip(ga, ex4) if e["E_aug_size"] == a["global_min"] + 1)
    assert (seeded_opt, seeded_plus1) == (561, 15)

    nat_opt = sum(1 for a, b in zip(ga, b4) if b["natural"] == a["global_min"])
    rand_a_opt = sum(1 for a, b in zip(ga, b4) if b["random"][0] == a["global_min"])
    best4_opt = sum(
        1 for a, b in zip(ga, b4) if min(b["natural"], b["reverse"], *b["random"]) == a["global_min"]
    )
    assert (nat_opt, rand_a_opt, best4_opt) == (47, 298, 402)
    print(
        f"  True opt: 6(216), 8(324), 9(36), mean=7.31; certified without Z3 (324 packing + 252 B&B); "
        f"seeded opt=561/576 (+1 on 15), best4 opt=402/576, RandA opt=298/576, nat opt=47/576 OK"
    )


def check_table3b_baselines() -> None:
    print("\n=== Table 3(b): Matched full-array baselines (n=3,4,5) ===")
    # n=3
    b3 = load("baselines/n3_baseline_sample.json")
    b3_all = b3["x0"] + b3["x1"]
    s3 = [3] * 8
    nat3 = [r["natural"] for r in b3_all]
    rev3 = [r["reverse"] for r in b3_all]
    ra3 = [r["random"][0] for r in b3_all]
    rb3 = [r["random"][1] for r in b3_all]
    best3 = [min(r["natural"], r["reverse"], *r["random"]) for r in b3_all]
    assert (
        round(statistics.mean(nat3), 2),
        round(statistics.mean(rev3), 2),
        round(statistics.mean(ra3), 2),
        round(statistics.mean(rb3), 2),
        round(statistics.mean(best3), 2),
    ) == (3.25, 3.25, 3.00, 3.12, 3.00)
    wtl3_n = (sum(a < b for a, b in zip(s3, nat3)), sum(a == b for a, b in zip(s3, nat3)), sum(a > b for a, b in zip(s3, nat3)))
    wtl3_b = (sum(a < b for a, b in zip(s3, best3)), sum(a == b for a, b in zip(s3, best3)), sum(a > b for a, b in zip(s3, best3)))
    assert (wtl3_n, wtl3_b) == ((2, 6, 0), (0, 8, 0))
    print(f"  n=3 (8 pairs): seeded=3.00, nat/rev=3.25/3.25, randA/B=3.00/3.12, best4=3.00, W/T/L={wtl3_n} / {wtl3_b} OK")

    # n=4 (all 576)
    ex4 = [r["E_aug_size"] for r in load("exact_closure/n4_x0_exact_closure.json")]
    b4 = load("baselines/n4_baseline_all576.json")["results"]
    nat4 = [r["natural"] for r in b4]
    rev4 = [r["reverse"] for r in b4]
    ra4 = [r["random"][0] for r in b4]
    rb4 = [r["random"][1] for r in b4]
    best4 = [min(r["natural"], r["reverse"], *r["random"]) for r in b4]
    assert (
        round(statistics.mean(ex4), 2),
        round(statistics.mean(nat4), 2),
        round(statistics.mean(rev4), 2),
        round(statistics.mean(ra4), 2),
        round(statistics.mean(rb4), 2),
        round(statistics.mean(best4), 2),
    ) == (7.34, 9.28, 9.28, 7.90, 7.92, 7.64)
    wtl4_n = (sum(a < b for a, b in zip(ex4, nat4)), sum(a == b for a, b in zip(ex4, nat4)), sum(a > b for a, b in zip(ex4, nat4)))
    wtl4_b = (sum(a < b for a, b in zip(ex4, best4)), sum(a == b for a, b in zip(ex4, best4)), sum(a > b for a, b in zip(ex4, best4)))
    assert (wtl4_n, wtl4_b) == ((529, 47, 0), (166, 409, 1))
    print(f"  n=4 (576 pairs): seeded=7.34, nat/rev=9.28/9.28, randA/B=7.90/7.92, best4=7.64, W/T/L={wtl4_n} / {wtl4_b} OK")

    # n=5 (100 matched prefix via manifest)
    m5 = load("baselines/n5_baseline_100_manifest.json")
    b5 = load("baselines/n5_baseline_sample_100.json")["results"]
    ents = m5["entries"]
    assert len(ents) == 100
    s5 = [e["seeded_unrestricted_size"] for e in ents]
    nat5 = [e["baseline_natural"] for e in ents]
    rev5 = [e["baseline_reverse"] for e in ents]
    ra5 = [r["random"][0] for r in b5]
    rb5 = [r["random"][1] for r in b5]
    best5 = [e["baseline_best_of_4"] for e in ents]
    q5 = [e["seeded_queries"] for e in ents]
    assert (
        round(statistics.mean(s5), 2),
        round(statistics.mean(nat5), 2),
        round(statistics.mean(rev5), 2),
        round(statistics.mean(ra5), 2),
        round(statistics.mean(rb5), 2),
        round(statistics.mean(best5), 2),
    ) == (13.49, 14.84, 14.92, 13.23, 13.34, 12.89)
    assert round(statistics.mean(q5), 2) == 22.65
    wtl5_n = (sum(a < b for a, b in zip(s5, nat5)), sum(a == b for a, b in zip(s5, nat5)), sum(a > b for a, b in zip(s5, nat5)))
    wtl5_r = (sum(a < b for a, b in zip(s5, rev5)), sum(a == b for a, b in zip(s5, rev5)), sum(a > b for a, b in zip(s5, rev5)))
    wtl5_ra = (sum(a < b for a, b in zip(s5, ra5)), sum(a == b for a, b in zip(s5, ra5)), sum(a > b for a, b in zip(s5, ra5)))
    wtl5_rb = (sum(a < b for a, b in zip(s5, rb5)), sum(a == b for a, b in zip(s5, rb5)), sum(a > b for a, b in zip(s5, rb5)))
    wtl5_b = (sum(a < b for a, b in zip(s5, best5)), sum(a == b for a, b in zip(s5, best5)), sum(a > b for a, b in zip(s5, best5)))
    assert (wtl5_n, wtl5_r, wtl5_ra, wtl5_rb, wtl5_b) == ((68, 26, 6), (80, 14, 6), (18, 45, 37), (27, 45, 28), (7, 47, 46))
    diffs_b = [a - b for a, b in zip(s5, best5)]
    ci95_b = 1.96 * statistics.stdev(diffs_b) / math.sqrt(len(diffs_b))
    assert (round(statistics.mean(diffs_b), 2), round(ci95_b, 2)) == (0.60, 0.19)
    diffs_ra = [a - b for a, b in zip(s5, ra5)]
    ci95_ra = 1.96 * statistics.stdev(diffs_ra) / math.sqrt(len(diffs_ra))
    assert (round(statistics.mean(diffs_ra), 2), round(ci95_ra, 2)) == (0.26, 0.19)
    s5_sum = load("n5_closure_1000_summary.json")
    assert round(s5_sum["mean_time_s_first100"], 2) == 9.66
    assert round(statistics.mean(r["time_s"] for r in b5), 2) == 43.51
    print(
        f"  n=5 (100 pairs): seeded=13.49, nat/rev=14.84/14.92, randA/B=13.23/13.34, best4=12.89, "
        f"W/T/L nat={wtl5_n} randA={wtl5_ra} (+0.26+/-0.19) randB={wtl5_rb} best4={wtl5_b} (+0.60+/-0.19), "
        f"queries=22.65/125, seeded_time=9.66s, base_time=43.51s OK"
    )


def check_table3c_ablations() -> None:
    print("\n=== Table 3(c) & Sec. 3.1/6.2/6.3: Starting-point ablations (n=4 & n=5) ===")
    a4 = load("ablations/n4_greedy_ablation_576.json")["summary"]
    assert a4["example1_e_star_union_O_completions"] == 6
    assert a4["family_aware_min_dist"] == {"3": 216, "4": 360}
    assert a4["family_aware_min_lt_e_star"] == 468
    assert (a4["cyclic_family_aware_min"], a4["cyclic_e_star_size"]) == (4, 4)
    assert (round(a4["alg1_seeded"]["mean_size"], 2), round(a4["alg1_seeded"]["mean_queries"], 2), a4["alg1_seeded"]["optimal_count"]) == (7.97, 13.04, 261)
    assert (round(a4["alg1_random_same_size"]["mean_size"], 2), round(a4["alg1_random_same_size"]["mean_queries"], 2), a4["alg1_random_same_size"]["optimal_count"]) == (8.16, 15.80, 236)
    assert (round(a4["alg1_empty"]["mean_size"], 2), round(a4["alg1_empty"]["mean_queries"], 2), a4["alg1_empty"]["optimal_count"]) == (9.06, 22.35, 62)
    print(
        "  n=4 (576): d_F={3:216, 4:360}, 468<|E*|, E*U O=6; Alg1 E*=7.97(261)/13.04q, "
        "Rand=8.16(236)/15.80q, Empty=9.06(62)/22.35q OK"
    )

    a5 = load("ablations/n5_ablation_100.json")
    m5 = load("baselines/n5_baseline_100_manifest.json")["entries"]
    recs = a5["records"]
    assert len(recs) == 100
    assert all(r["target_sha256"] == e["target_sha256"] for r, e in zip(recs, m5))
    s5_v1 = [e["seeded_unrestricted_size"] for e in m5]
    q5_v1 = [e["seeded_queries"] for e in m5]
    s5_re = [r["alg1_seeded"]["final_size"] for r in recs]
    q5_re = [r["alg1_seeded"]["queries"] for r in recs]
    s5_rs = [r["alg1_random_same_size"]["final_size"] for r in recs]
    q5_rs = [r["alg1_random_same_size"]["queries"] for r in recs]
    s5_em = [r["alg1_empty_randdiff"]["final_size"] for r in recs]
    q5_em = [r["alg1_empty_randdiff"]["queries"] for r in recs]
    s5_fa = [r["full_random_A"]["final_size"] for r in recs]
    assert (round(statistics.mean(s5_re), 2), round(statistics.mean(q5_re), 2)) == (13.46, 22.95)
    assert sum(a != b for a, b in zip(s5_v1, s5_re)) == 18
    assert sum(a != b for a, b in zip(q5_v1, q5_re)) == 52
    assert (round(statistics.mean(s5_rs), 2), round(statistics.mean(q5_rs), 2)) == (13.75, 27.63)
    assert (round(statistics.mean(s5_em), 2), round(statistics.mean(q5_em), 2)) == (13.23, 34.26)
    assert round(statistics.mean(s5_fa), 2) == 13.23

    # Canonical v1.0.0-anchored paired comparisons reported in Sec. 6.3
    for label, other, exp_diff, exp_ci, exp_wtl in [
        ("vs same-size rand", s5_rs, -0.26, 0.24, (43, 27, 30)),
        ("vs empty randdiff", s5_em, 0.26, 0.22, (22, 42, 36)),
        ("vs full Rand A", s5_fa, 0.26, 0.19, (18, 45, 37)),
    ]:
        diffs = [a - b for a, b in zip(s5_v1, other)]
        ci = 1.96 * statistics.stdev(diffs) / math.sqrt(len(diffs))
        wtl = (sum(d < 0 for d in diffs), sum(d == 0 for d in diffs), sum(d > 0 for d in diffs))
        assert (round(statistics.mean(diffs), 2), round(ci, 2), wtl) == (exp_diff, exp_ci, exp_wtl), (
            f"Mismatch on {label}: got {(round(statistics.mean(diffs),2), round(ci,2), wtl)}"
        )
    print(
        "  n=5 (100): SHA-256 100/100 matched; same-size rand=13.75/27.63q (-0.26+/-0.24, 43/27/30), "
        "empty=13.23/34.26q (+0.26+/-0.22, 22/42/36); solver-rerun shift=18/100 sizes, 52/100 queries (13.46/22.95) OK"
    )


def check_conj1_and_proofcheck() -> None:
    print("\n=== Conjecture 1 (n=4,k=4 & n=5,k=3) and DRAT/LRAT proof-checks ===")
    c44 = load("conj1/conj1_n4_k4_s13824_seed0.json")
    assert c44["n"] == 4 and c44["k"] == 4 and c44["exhaustive"] is True
    assert c44["samples"] == 13824 and c44["sat_checked"] == 13824 and c44["unsat"] == []
    c53 = load("conj1/conj1_n5_k3_s1000_seed2026.json")
    assert c53["n"] == 5 and c53["k"] == 3 and c53["samples"] == 1000
    assert c53["sat_checked"] == 1000 and c53["unsat"] == []
    print("  Conjecture 1: (4,4) 13824/13824 exhaustive SAT-checked; (5,3) 1000/1000 SAT-checked OK")

    t2 = load("proofcheck/table2_and_controls.json")
    assert t2["failures"] == []
    assert len(t2["table2"]) == 17 and all(r["verdict"] == "UNIQUE" for r in t2["table2"])
    tot_t2_del = sum(r["cells"] for r in t2["deletion_controls"])
    assert tot_t2_del == 142
    assert all(r["deletions_with_checked_second_completion"] == r["cells"] for r in t2["deletion_controls"])
    assert len(t2["contamination"]) == 10 and all(r["pass"] for r in t2["contamination"])

    n5_recs = []
    for lo, hi in [(0, 250), (250, 500), (500, 750), (750, 1000)]:
        ch = load(f"proofcheck/n5_proofcheck_{lo}_{hi}.json")
        assert ch["failures"] == []
        n5_recs.extend(ch["records"])
    assert len(n5_recs) == 1000
    assert all(r["unrestricted"]["verdict"] == "UNIQUE" and r["protected"]["verdict"] == "UNIQUE" for r in n5_recs)
    tot_n5_del = sum(r["unrestricted_deletions_ok"] for r in n5_recs)
    assert tot_n5_del == 13391
    assert all(r["unrestricted_deletions_ok"] == r["unrestricted"]["size"] for r in n5_recs)
    u_sizes = [r["unrestricted"]["size"] for r in n5_recs]
    p_sizes = [r["protected"]["size"] for r in n5_recs]
    u_mean = statistics.mean(u_sizes)
    p_mean = statistics.mean(p_sizes)
    u_sd = statistics.stdev(u_sizes)
    p_sd = statistics.stdev(p_sizes)
    assert (round(u_mean, 3), round(p_mean, 3)) == (13.391, 13.981)
    assert (round(u_sd, 4), round(u_sd, 2)) == (0.9050, 0.90)
    assert (round(p_sd, 4), round(p_sd, 2)) == (0.9998, 1.00)
    print(
        f"  DRAT+LRAT proof-check: Table 2 17/17 UNIQUE ({tot_t2_del} deletions, 10/10 contamination caught); "
        f"n=5 2000/2000 UNIQUE ({tot_n5_del} deletions, means {u_mean:.3f}/{p_mean:.3f}, unrounded SD {u_sd:.4f}->{u_sd:.2f}/{p_sd:.4f}->{p_sd:.2f}) OK"
    )


if __name__ == "__main__":
    check_table2_cyclic_attainment()
    check_table3a_exact_and_n5_summary()
    check_sec62_n4_optimality_gap()
    check_table3b_baselines()
    check_table3c_ablations()
    check_conj1_and_proofcheck()
    print("\nALL STORED DATA AUDITS PASSED.")
