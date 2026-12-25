# Separating Family-Aware and Family-Oblivious Defining Sets in Anchored Latin Hypercubes

Code, verification scripts, DRAT/LRAT proof-checking pipeline, starting-point ablations, and archived computational records accompanying the JIP manuscript:

> **Separating Family-Aware and Family-Oblivious Defining Sets in Anchored Latin Hypercubes**  
> Tao-Hsiang Chang, Hao-Yi Hsu, Masahiro Mambo, and Raylin Tso

## Contents Overview

1. **Finite checks for the separation theorems (`scripts/verify_separation.py`):** Corollary 1 upper bound ($n=4,6$), Proposition 2 $\mathbb{F}_2$ switch lower bound ($n=4, k=3$ exhaustive across all 4 anchors + $(4,4),(6,3)$ checks), Theorem 3 full-face threshold ($n=3$ sharpness at $k=3,4$; constructive proof verified across all 576 members of $\mathcal{F}_4(0)$ and prime $n=5$), Theorem 4 antipodal-block counts ($n=4,6,8$; $k=3$–$5$), Table 1 ($n=4, k=3$ exact witnesses including $\Estar \cup O^{(3)} = 6$ completions), Remark 1 (270-case seed-block check), and Remark 2 (composite-order $3^k$ block switch at $n=9, k=3$).
2. **Additional finite cross-checks of Theorem 3 (`scripts/conj1_faces.py`):** Independent computational cross-check of full-face non-uniqueness over all $13{,}824$ anchored members at $(n,k)=(4,4)$ and $1{,}000$ sampled anchored members at $(n,k)=(5,3)$, with every alternative hypercube verified in Python (`data/conj1/`).
3. **Exact-attainment computations for cyclic members (`scripts/exp_b_n4k4_cyclic.py`, `exp_c_extend.py`, `exp_d_n6k3.py`, `recheck_onehot.py`):** Table 2 attainment of $m^k$ and conditioned bounds across $(n,k) \in \{(4,3),(4,4),(4,5),(6,3)\}$ (Conjecture 1 evidence), independently rechecked under Boolean one-hot Z3 encoding (`15/15` witnesses) and formally proof-checked via DRAT + LRAT (`17/17` witnesses).
4. **Solver-free exact global optima and deterministic Algorithm 1 ablation at $n=4, k=3$ (`scripts/exp_a_n4k3_global_min.py`, `exp_a_bnb_certify.py`, `run_n4_baseline_all576.py`, `run_n4_greedy_ablation.py`):** True minimum global defining-set sizes for all 576 targets in $\mathcal{F}_4(0)$ (324 certified by disjoint-conflict packing, 252 by pure-Python branch-and-bound), the all-576 full-array baseline (`data/n4_global_min/`, `data/baselines/`), exact family-aware minima $d_{\mathcal{F}}(L)$ over all 64 cells (`216` size 3, `360` size 4, `468/576 < |E*|`), and deterministic Algorithm 1 starting-point ablation (`261/576` from $\Estar$, `236/576` from same-size random seed, `62/576` from $\emptyset$; `data/ablations/n4_greedy_ablation_576.json`).
5. **1,000-pair $n=5$ closure, matched full-array baselines, and starting-point ablation (`scripts/run_n5_dual_1000.py`, `run_baseline_n5_100.py`, `run_n5_ablation_100.py`, `generate_n5_baseline_manifest.py`, `verify_n5_dual.py`):** 1,000-pair SMT closure dataset (distributed as a compressed GitHub Release asset `n5_dual_pruning_sample_1000.json.gz`), 100-target matched baseline, SHA-256 pairing manifest (`data/baselines/n5_baseline_100_manifest.json`), and matched 100-target starting-point ablation (`data/ablations/n5_ablation_100.json`).
   - *Reproducibility and solver-state note:* Algorithm 1 takes whichever conflict cube Z3 returns, so individual target outcomes depend on Z3's shared-context state across prior calls. Rerunning the 100-target prefix interleaved with the ablation controls (`run_n5_ablation_100.py`) shifted final sizes on `18/100` targets (by up to 2 entries) and queries on `52/100`, while the means moved only from `13.49 / 22.65` (`v1.0.0`) to `13.46 / 22.95`. Table 3(b)–(c) report the canonical `v1.0.0` seeded row (`13.49 / 22.65`) alongside the matched control rows; exact `v1.0.0` per-target trajectories are reproduced by running `run_n5_dual_1000.py` in sequence under Z3 v4.16.0. Because `run_n5_ablation_100.py` ran across 10 concurrent chunk processes, its recorded wall-clock seconds reflect shared-load execution and are not reported as single-core timings in the paper.
   - *Legacy metadata notes:* (i) `data/exact_closure/n3_x0_exact_closure.json` and `n3_x1_exact_closure.json` are byte-identical because they record size-only summaries, which are invariant under anchor translation (§6.1). (ii) The archived raw file `n5_dual_pruning_sample_1000.json` is retained byte-for-byte with its original SHA-256 digest; its embedded legacy `description` string erroneously noted that `random.sample` was not size-nested (in fact, seed 7's 100-target and 200-target draws are exact prefixes).
6. **Independent DRAT/LRAT proof-checking pipeline (`scripts/proofcheck.py`, `scripts/run_proofcheck_table2.py`, `scripts/run_proofcheck_n5.py`):** Re-encodes uniqueness as CNF, checks every base clause against the target before solving, and accepts UNSAT only if **both** `drat-trim` (`s VERIFIED`) and `lrat-check` (`c VERIFIED`) accept CaDiCaL's proof. Certifies all `17/17` Table 2 witnesses (+ `142` single-cell deletion controls + `10/10` adversarial contamination tests) and all `2,000/2,000` $n=5$ final certificates (+ `13,391` single-cell deletion controls) with zero failures (`data/proofcheck/`).

## Environment Setup

Verified on Python 3.9–3.11 (macOS / Linux). Standard-library checks (`verify_tables.py`, `verify_separation.py`, `run_n4_greedy_ablation.py`, `verify_n5_dual.py --witness-only`, `generate_n5_baseline_manifest.py`) require no external packages. For SMT / hitting-set / ablation scripts:

```bash
pip install -r requirements.txt
```

To re-run the DRAT/LRAT proof-checking scripts from scratch, build the pinned upstream binaries (`cadical`, `drat-trim`, `lrat-check`) using `scripts/build_proofcheck_tools.sh` (nothing is installed system-wide) and pass `PROOFCHECK_BIN_DIR`:
- **CaDiCaL `rel-3.1.1`** (`github.com/arminbiere/cadical`, commit `601d873c26b9061c6f35a5a39d59a18ed175010e`)
- **drat-trim & lrat-check** (`github.com/marijnheule/drat-trim`, commit `2e3b2dc0ecf938addbd779d42877b6ed69d9a985`)

```bash
bash scripts/build_proofcheck_tools.sh /tmp/proofcheck_tools
```

## Quick Verification (< 1 minute)

```bash
# 1. Audit stored data/ JSONs against every printed number in Tables 2–3, Sec. 3.1, 4.3, and 6 (< 2s, stdlib)
#    (Checks archived data consistency; steps 2–5 below perform independent live recomputation.)
python3 scripts/verify_tables.py

# 2. Live check of Cor. 1, Prop. 2, Thm. 3 (n=3 + 576/576 + prime n=5), Thm. 4, Table 1, Rem. 1–2 (~45s, stdlib)
python3 scripts/verify_separation.py

# 3. Live deterministic Algorithm 1 ablation + exact family-aware minima at n=4 (~11s, stdlib)
python3 scripts/run_n4_greedy_ablation.py --out /tmp/n4_ablation_recheck.json

# 4. Live Boolean one-hot Z3 recheck of all 15 Table 2 witnesses (~15s, requires z3-solver)
python3 scripts/recheck_onehot.py

# 5. Live DRAT + LRAT proof-check of all 17 Table 2 witnesses + 142 deletion controls + 10 contamination tests (~7s)
#    (--out writes to /tmp so archived data/proofcheck/ checksums stay untouched.)
PROOFCHECK_BIN_DIR=/tmp/proofcheck_tools/bin python3 -B scripts/run_proofcheck_table2.py --out /tmp/table2_recheck.json
```

## Verifying the 1,000-Pair $n=5$ Release Asset

Because `n5_dual_pruning_sample_1000.json` is ~133 MiB uncompressed (exceeding GitHub's 100 MiB file limit), it is distributed as a compressed checksummed Release asset (`n5_dual_pruning_sample_1000.json.gz` + `SHA256SUMS.txt`). Download both files from the GitHub Release page into `release_assets/`, then run:

```bash
# Verify SHA-256 checksums across the release asset and all tracked data/ files
shasum -a 256 -c release_assets/SHA256SUMS.txt

# Solver-free witness verification across all 1,000 n=5 records (~25s, stdlib)
python3 scripts/verify_n5_dual.py release_assets/n5_dual_pruning_sample_1000.json.gz --witness-only

# Replay the 100-target seed-7 pairing manifest and verify 100/100 SHA-256 matches (~3s, stdlib)
python3 scripts/generate_n5_baseline_manifest.py

# Live DRAT + LRAT proof-check of all 2,000 n=5 certificates + 13,391 deletion controls (~4 min per 250-record chunk)
PROOFCHECK_BIN_DIR=/tmp/proofcheck_tools/bin python3 -B scripts/run_proofcheck_n5.py 0 250 --out /tmp/n5_0_250.json
```

## Claim-to-Artifact Map

| Paper Location | Claim / Table | Reproducing Script | Archived Data |
|---|---|---|---|
| Sec. 3.2, 4.1, 4.2, Table 1, Rem. 1–2 | Cor. 1, Prop. 2 ($\mathbb{F}_2$ switch), Thm. 3 ($n=3$ + 576/576 + prime $n=5$), Thm. 4, Table 1, Rem. 1 (270 cases), Rem. 2 ($n=9$) | `scripts/verify_separation.py` | Computed live (~45s) |
| Sec. 4.1 (extra cross-check) | Full-face non-uniqueness cross-check: 13,824/13,824 at $(4,4)$ and 1,000/1,000 at $(5,3)$ | `scripts/conj1_faces.py` | `data/conj1/*.json` |
| Sec. 4.3, Table 2, Conj. 1; Sec. 6.2 | Exact attainment & Alg. 1 closure at $(4,3),(4,4),(4,5),(6,3)$ + one-hot & DRAT/LRAT proof-checks (`17/17`) | `scripts/exp_b_n4k4_cyclic.py`, `exp_c_extend.py`, `exp_d_n6k3.py`, `recheck_onehot.py`, `run_proofcheck_table2.py` | `data/cyclic_attainment/*.json`, `data/proofcheck/table2_and_controls.json` |
| Sec. 6.1, Table 3(a) ($n=3,4$) | Exact minimum-hitting-set closure across all 584 pairs | `scripts/run_exact_closure.py` | `data/exact_closure/*.json` |
| Sec. 6.1, Table 3(a) ($n=5$) | 1,000-pair SMT closure (seed 7), dual pruning modes, SD (0.90 / 1.00) & 95% CI, DRAT/LRAT proof-checks (`2,000/2,000`) | `scripts/run_n5_dual_1000.py`, `verify_n5_dual.py`, `run_proofcheck_n5.py` | `data/n5_closure_1000_summary.json`, `data/proofcheck/n5_proofcheck_*.json`, Release `.json.gz` |
| Sec. 3.1, 6.2, Table 3(c) ($n=4$) | Solver-free true global optima (`561/576` exact seeded), off-face $d_{\mathcal{F}}$ (`468/576`), deterministic Alg. 1 ablation (`261/236/62`) | `scripts/exp_a_n4k3_global_min.py`, `exp_a_bnb_certify.py`, `run_n4_greedy_ablation.py` | `data/n4_global_min/*.json`, `data/ablations/n4_greedy_ablation_576.json` |
| Sec. 6.3, Table 3(b)–(c) ($n=3,4,5$) | Matched full-array baselines (Nat/Rev/Rand A/B/Best-4) + $n=5$ 100-target starting-point ablation & SHA-256 manifest | `scripts/run_n4_baseline_all576.py`, `run_baseline_n5_100.py`, `run_n5_ablation_100.py`, `generate_n5_baseline_manifest.py` | `data/baselines/*.json`, `data/ablations/n5_ablation_100.json` |

## License

MIT License — see [LICENSE](LICENSE).
