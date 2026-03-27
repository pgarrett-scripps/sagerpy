from dataclasses import dataclass
from pathlib import Path

import polars as pl


@dataclass
class SagePsmResults:
    df: pl.DataFrame

    @classmethod
    def from_file(cls, path: Path) -> "SagePsmResults":
        match path.suffix:
            case ".tsv":
                return cls(pl.read_csv(path, separator="\t"))
            case ".parquet":
                return cls(pl.read_parquet(path))
            case _:
                raise ValueError(f"Unsupported format: {path.suffix}")

    # --- Filtering ---

    def filter_spectrum_q(self, q: float = 0.01) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("spectrum_q") <= q))

    def filter_peptide_q(self, q: float = 0.01) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("peptide_q") <= q))

    def filter_protein_q(self, q: float = 0.01) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("protein_q") <= q))

    def targets(self) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("label") == 1))

    def decoys(self) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("label") == -1))

    def filter_rank(self, rank: int = 1) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("rank") <= rank))

    def filter_charge(self, min_z: int = 2, max_z: int = 4) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("charge").is_between(min_z, max_z)))

    def filter_missed_cleavages(self, max_mc: int = 2) -> "SagePsmResults":
        return SagePsmResults(self.df.filter(pl.col("missed_cleavages") <= max_mc))

    # --- Accessors ---

    def unique_peptides(self, q: float = 0.01) -> pl.Series:
        return self.filter_peptide_q(q).targets().df["peptide"].unique()

    def unique_proteins(self, q: float = 0.01) -> pl.Series:
        return self.filter_protein_q(q).targets().df["proteins"].str.split(";").explode().unique()

    def by_filename(self) -> dict[str, "SagePsmResults"]:
        return {key[0]: SagePsmResults(group) for key, group in self.df.group_by("filename")}

    # --- Stats ---

    def summary(
        self, spectrum_q: float = 0.01, peptide_q: float = 0.01, protein_q: float = 0.01
    ) -> dict:
        targets = self.targets()
        return {
            "total_psms": len(self.df),
            "target_psms": len(targets.df),
            "psms_at_spectrum_q": len(targets.filter_spectrum_q(spectrum_q).df),
            "unique_peptides_at_peptide_q": len(targets.unique_peptides(peptide_q)),
            "unique_proteins_at_protein_q": len(targets.unique_proteins(protein_q)),
        }

    def head(self, n: int = 5) -> pl.DataFrame:
        return self.df.head(n)

    def __len__(self) -> int:
        return len(self.df)

    def __repr__(self) -> str:
        return f"SagePsmResults(n={len(self.df)})"
