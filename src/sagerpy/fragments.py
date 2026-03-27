from dataclasses import dataclass
from pathlib import Path

import polars as pl


@dataclass
class SageFragmentResults:
    df: pl.DataFrame

    @classmethod
    def from_file(cls, path: Path) -> "SageFragmentResults":
        match path.suffix:
            case ".tsv":
                return cls(pl.read_csv(path, separator="\t"))
            case ".parquet":
                return cls(pl.read_parquet(path))
            case _:
                raise ValueError(f"Unsupported format: {path.suffix}")

    def filter_psm(self, psm_id: int) -> "SageFragmentResults":
        return SageFragmentResults(self.df.filter(pl.col("psm_id") == psm_id))

    def filter_type(self, fragment_type: str) -> "SageFragmentResults":
        return SageFragmentResults(self.df.filter(pl.col("fragment_type") == fragment_type))

    def filter_charge(self, charge: int) -> "SageFragmentResults":
        return SageFragmentResults(self.df.filter(pl.col("fragment_charge") == charge))

    def with_ppm_error(self) -> "SageFragmentResults":
        """Add a ppm_error column: (experimental - calculated) / calculated * 1e6."""
        return SageFragmentResults(
            self.df.with_columns(
                ((pl.col("fragment_mz_experimental") - pl.col("fragment_mz_calculated"))
                 / pl.col("fragment_mz_calculated") * 1e6).alias("ppm_error")
            )
        )

    def head(self, n: int = 5) -> pl.DataFrame:
        return self.df.head(n)

    def __len__(self) -> int:
        return len(self.df)

    def __repr__(self) -> str:
        return f"SageFragmentResults(n={len(self.df)})"
