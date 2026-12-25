"""Reconstruct the pairing for the 100-target n=5 baseline.

Replays the seed-7 target sampler in run_baseline_n5_100.py and matches the
reconstructed component indices and target hashes to the closure archive.
The baseline scores are attached in recorded row order because the original
baseline records contain no target IDs.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import pathlib
import random
import sys

SCRIPTS_DIR = pathlib.Path(__file__).resolve().parent
CORE_DIR = SCRIPTS_DIR / "core"
REPO_ROOT = SCRIPTS_DIR.parent
DATA_DIR = REPO_ROOT / "data" / "baselines"
RELEASE_DIR = REPO_ROOT / "release_assets"
if str(CORE_DIR) not in sys.path:
    sys.path.insert(0, str(CORE_DIR))

from phase4_verify import (  # noqa: E402
    all_ls_with_fixed_col,
    all_ls_with_fixed_row,
    build_L,
)


def main() -> None:
    n, x, sample_size, seed = 5, 0, 100, 7
    c2_class = all_ls_with_fixed_row(n, x)
    c3_class = all_ls_with_fixed_col(n, col=0)
    all_pairs = [(i, j) for i in range(len(c2_class)) for j in range(len(c3_class))]
    rng = random.Random(seed)
    sampled_pairs = rng.sample(all_pairs, sample_size)

    baseline_path = DATA_DIR / "n5_baseline_sample_100.json"
    baseline_bytes = baseline_path.read_bytes()
    baseline_doc = json.loads(baseline_bytes)
    assert (baseline_doc["n"], baseline_doc["x"], baseline_doc["seed"]) == (n, x, seed)
    assert baseline_doc["sample_size"] == sample_size
    baseline_rows = baseline_doc["results"]
    assert len(baseline_rows) == sample_size

    closure_raw = RELEASE_DIR / "n5_dual_pruning_sample_1000.json"
    closure_gz = RELEASE_DIR / "n5_dual_pruning_sample_1000.json.gz"
    if closure_raw.exists():
        closure_bytes = closure_raw.read_bytes()
        closure_name = closure_raw.name
    elif closure_gz.exists():
        closure_bytes = gzip.decompress(closure_gz.read_bytes())
        closure_name = closure_raw.name
    else:
        raise FileNotFoundError(
            f"Place n5_dual_pruning_sample_1000.json(.gz) in {RELEASE_DIR}"
        )
    closure_sha = hashlib.sha256(closure_bytes).hexdigest()
    closure_doc = json.loads(closure_bytes)
    del closure_bytes
    assert (closure_doc["n"], closure_doc["x"], closure_doc["seed"]) == (n, x, seed)
    closure_rows = closure_doc["results"]
    assert len(closure_rows) >= sample_size

    entries = []
    for idx, (c2_idx, c3_idx) in enumerate(sampled_pairs):
        L = build_L(c2_class[c2_idx], c3_class[c3_idx], n)
        sha = hashlib.sha256(json.dumps(L, separators=(",", ":")).encode()).hexdigest()

        cr = closure_rows[idx]
        assert cr["C2_index"] == c2_idx, f"Row {idx}: C2_index mismatch"
        assert cr["C3_index"] == c3_idx, f"Row {idx}: C3_index mismatch"
        assert cr["target_sha256"] == sha, f"Row {idx}: target_sha256 mismatch"

        br = baseline_rows[idx]
        best4 = min(br["natural"], br["reverse"], *br["random"])
        seeded_queries = cr["rounds"] + cr["|E*|"] + cr["|added|"]
        entries.append(
            {
                "row_index": idx,
                "C2_index": c2_idx,
                "C3_index": c3_idx,
                "target_sha256": sha,
                "e_star_size": cr["|E*|"],
                "seeded_unrestricted_size": cr["|E**|_unrestricted"],
                "seeded_queries": seeded_queries,
                "baseline_natural": br["natural"],
                "baseline_reverse": br["reverse"],
                "baseline_random": br["random"],
                "baseline_best_of_4": best4,
            }
        )

    manifest = {
        "description": (
            "Targets reconstructed from run_baseline_n5_100.py match the closure "
            "prefix by component indices and SHA-256 target hashes. Original "
            "baseline scores are joined by row order; their records have no target IDs."
        ),
        "n": n,
        "x": x,
        "seed": seed,
        "sample_size": sample_size,
        "reconstructed_targets_matched_to_closure": len(entries),
        "input_file_sha256": {
            baseline_path.name: hashlib.sha256(baseline_bytes).hexdigest(),
            closure_name: closure_sha,
        },
        "summary": {
            "mean_seeded_unrestricted": round(
                sum(e["seeded_unrestricted_size"] for e in entries) / sample_size, 4
            ),
            "mean_baseline_natural": round(
                sum(e["baseline_natural"] for e in entries) / sample_size, 4
            ),
            "mean_baseline_reverse": round(
                sum(e["baseline_reverse"] for e in entries) / sample_size, 4
            ),
            "mean_baseline_best_of_4": round(
                sum(e["baseline_best_of_4"] for e in entries) / sample_size, 4
            ),
            "mean_seeded_queries": round(
                sum(e["seeded_queries"] for e in entries) / sample_size, 4
            ),
            "full_array_queries_single_pass": n**3,
        },
        "entries": entries,
    }
    out_path = DATA_DIR / "n5_baseline_100_manifest.json"
    out_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {out_path} ({len(entries)}/{sample_size} reconstructed targets match the closure archive)")
    print("Summary:", manifest["summary"])


if __name__ == "__main__":
    main()
