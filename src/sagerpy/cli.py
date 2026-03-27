"""CLI entry points for sagerpy."""

import argparse
import shutil
from pathlib import Path

import polars as pl

from .config import SAGE_CONFIG, SAGE_LFQ_PREFIX, SAGE_MATCHED_FRAGMENT_FILE_PREFIX, SAGE_RESULTS_PREFIX
from .results import SageResults, _read_df


def filter_cmd(args: argparse.Namespace) -> None:
    src = Path(args.results_dir)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    sr = SageResults(src)

    # --- PSMs ---
    psm = sr.get_psm_results()
    match args.level:
        case "spectrum":
            filtered = psm.filter_spectrum_q(args.q).targets()
        case "peptide":
            filtered = psm.filter_peptide_q(args.q).targets()
        case "protein":
            filtered = psm.filter_protein_q(args.q).targets()

    suffix = sr.results_path.suffix
    filtered.df.write_csv(out / f"{SAGE_RESULTS_PREFIX}{suffix}", separator="\t")
    print(f"PSMs: {len(psm)} → {len(filtered)}")

    psm_ids = set(filtered.df["psm_id"].to_list())
    peptides = set(filtered.df["peptide"].to_list())

    # --- Fragments ---
    frag_path = sr.fragment_matches_path
    if frag_path is not None:
        frags = _read_df(frag_path)
        frags_filtered = frags.filter(pl.col("psm_id").is_in(psm_ids))
        frags_filtered.write_csv(
            out / f"{SAGE_MATCHED_FRAGMENT_FILE_PREFIX}{frag_path.suffix}", separator="\t"
        )
        print(f"Fragments: {len(frags)} → {len(frags_filtered)}")

    # --- LFQ ---
    lfq_path = sr.lfq_path
    if lfq_path is not None:
        lfq = _read_df(lfq_path)
        lfq_filtered = lfq.filter(pl.col("peptide").is_in(peptides))
        lfq_filtered.write_csv(out / f"{SAGE_LFQ_PREFIX}{lfq_path.suffix}", separator="\t")
        print(f"LFQ: {len(lfq)} → {len(lfq_filtered)}")

    # --- Config ---
    config_src = src / SAGE_CONFIG
    if config_src.exists():
        shutil.copy(config_src, out / SAGE_CONFIG)


def main() -> None:
    parser = argparse.ArgumentParser(prog="sagerpy", description="sagerpy utilities")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("filter", help="Filter Sage results by q-value")
    p.add_argument("results_dir", help="Sage results directory")
    p.add_argument("output", help="Output directory")
    p.add_argument("--q", type=float, default=0.01, help="Q-value threshold (default: 0.01)")
    p.add_argument(
        "--level",
        choices=["spectrum", "peptide", "protein"],
        default="peptide",
        help="Q-value level to filter on (default: peptide)",
    )

    args = parser.parse_args()
    match args.command:
        case "filter":
            filter_cmd(args)
