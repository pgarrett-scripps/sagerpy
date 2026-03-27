from dataclasses import dataclass
from pathlib import Path

import polars as pl

_LFQ_META_COLS = {"peptide", "charge", "proteins", "q_value", "score", "spectral_angle"}


@dataclass
class SageLfqResults:
    df: pl.DataFrame

    @classmethod
    def from_file(cls, path: Path) -> "SageLfqResults":
        match path.suffix:
            case ".tsv":
                return cls(pl.read_csv(path, separator="\t"))
            case ".parquet":
                return cls(pl.read_parquet(path))
            case _:
                raise ValueError(f"Unsupported format: {path.suffix}")

    @property
    def sample_columns(self) -> list[str]:
        return [c for c in self.df.columns if c not in _LFQ_META_COLS]

    def filter_q(self, q: float = 0.01) -> "SageLfqResults":
        return SageLfqResults(self.df.filter(pl.col("q_value") <= q))

    def to_long(self) -> pl.DataFrame:
        """Melt sample intensity columns into (peptide, sample, intensity) rows."""
        return self.df.unpivot(
            on=self.sample_columns,
            index=[c for c in self.df.columns if c in _LFQ_META_COLS],
            variable_name="sample",
            value_name="intensity",
        )

    def unique_peptides(self, q: float = 0.01) -> pl.Series:
        return self.filter_q(q).df["peptide"].unique()

    def unique_proteins(self, q: float = 0.01) -> pl.Series:
        return self.filter_q(q).df["proteins"].str.split(";").explode().unique()

    def head(self, n: int = 5) -> pl.DataFrame:
        return self.df.head(n)

    def __len__(self) -> int:
        return len(self.df)

    def __repr__(self) -> str:
        return f"SageLfqResults(n={len(self.df)}, samples={len(self.sample_columns)})"
