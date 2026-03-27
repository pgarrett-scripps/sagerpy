"""Generate small test fixtures from a Sage results directory.

Usage:
    uv run python scripts/make_test_data.py <results_dir> [--seed N] [--n N]

Outputs to tests/data/:
    results.sage.tsv          — N random PSMs
    matched_fragments.sage.tsv — fragments whose psm_id is in the sampled set
    lfq.tsv                   — LFQ rows whose (peptide, charge) appear in the sampled PSMs
    results.json              — copied as-is
"""

import argparse
import shutil
from pathlib import Path

import polars as pl


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--n", type=int, default=100)
    args = parser.parse_args()

    src = args.results_dir
    out = Path(__file__).parent.parent / "tests" / "data"
    out.mkdir(parents=True, exist_ok=True)

    # --- PSMs ---
    results_path = src / "results.sage.tsv"
    results = pl.read_csv(results_path, separator="\t")
    sample = results.sample(n=min(args.n, len(results)), seed=args.seed)
    sample.write_csv(out / "results.sage.tsv", separator="\t")
    print(f"PSMs: {len(sample)} rows")

    psm_ids = set(sample["psm_id"].to_list())
    peptides_charges = set(zip(sample["peptide"].to_list(), sample["charge"].to_list()))

    # --- Fragments ---
    frag_path = src / "matched_fragments.sage.tsv"
    if frag_path.exists():
        frags = pl.read_csv(frag_path, separator="\t")
        frags_filtered = frags.filter(pl.col("psm_id").is_in(psm_ids))
        frags_filtered.write_csv(out / "matched_fragments.sage.tsv", separator="\t")
        print(f"Fragments: {len(frags_filtered)} rows")
    else:
        print("No fragment file found, skipping")

    # --- LFQ ---
    lfq_path = src / "lfq.tsv"
    if lfq_path.exists():
        lfq = pl.read_csv(lfq_path, separator="\t")
        # LFQ uses charge=-1 for charge-combined rows, so match on peptide only
        peptides = {p for p, _ in peptides_charges}
        lfq_filtered = lfq.filter(pl.col("peptide").is_in(peptides))
        lfq_filtered.write_csv(out / "lfq.tsv", separator="\t")
        print(f"LFQ: {len(lfq_filtered)} rows")
    else:
        print("No LFQ file found, skipping")

    # --- Config ---
    config_path = src / "results.json"
    if config_path.exists():
        shutil.copy(config_path, out / "results.json")
        print("Copied results.json")


if __name__ == "__main__":
    main()
