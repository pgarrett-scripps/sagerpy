from dataclasses import dataclass
from pathlib import Path

import polars as pl
import spxtacular as spx

from .config import (
    SAGE_CONFIG,
    SAGE_LFQ_PREFIX,
    SAGE_MATCHED_FRAGMENT_FILE_PREFIX,
    SAGE_RESULTS_PREFIX,
    SageConfig,
)
from .fragments import SageFragmentResults
from .lfq import SageLfqResults
from .psm import SagePsmResults


def _read_df(path: Path) -> pl.DataFrame:
    match path.suffix:
        case ".tsv":
            return pl.read_csv(path, separator="\t")
        case ".parquet":
            return pl.read_parquet(path)
        case _:
            raise ValueError(f"Unsupported file format: {path.suffix}")


def _find_file(directory: Path, prefix: str) -> Path | None:
    """Return the first matching .tsv or .parquet file for a given prefix, or None."""
    for ext in (".tsv", ".parquet"):
        candidate = directory / f"{prefix}{ext}"
        if candidate.exists():
            return candidate
    return None


@dataclass
class RawFiles:
    files: dict[str, spx.DReader | spx.MzmlReader]


@dataclass
class SageResults:
    directory: Path

    @property
    def results_path(self) -> Path:
        path = _find_file(self.directory, SAGE_RESULTS_PREFIX)
        if path is None:
            raise FileNotFoundError(f"No results file found in {self.directory}")
        return path

    @property
    def fragment_matches_path(self) -> Path | None:
        return _find_file(self.directory, SAGE_MATCHED_FRAGMENT_FILE_PREFIX)

    @property
    def config_path(self) -> Path:
        path = self.directory / SAGE_CONFIG
        if not path.exists():
            raise FileNotFoundError(f"{SAGE_CONFIG} not found in {self.directory}")
        return path

    @property
    def lfq_path(self) -> Path | None:
        return _find_file(self.directory, SAGE_LFQ_PREFIX)

    @property
    def config(self) -> SageConfig:
        return SageConfig.from_file(self.config_path)

    def __enter__(self) -> "SageResults":
        return self

    def __exit__(self, *_: object) -> None:
        pass

    def get_lfq_df(self) -> pl.DataFrame | None:
        if self.lfq_path is None:
            return None
        return _read_df(self.lfq_path)

    def get_results_df(self) -> pl.DataFrame:
        return _read_df(self.results_path)

    def get_fragment_matches_df(self) -> pl.DataFrame | None:
        if self.fragment_matches_path is None:
            return None
        return _read_df(self.fragment_matches_path)

    def get_psm_results(self) -> SagePsmResults:
        return SagePsmResults.from_file(self.results_path)

    def get_lfq_results(self) -> SageLfqResults:
        if self.lfq_path is None:
            raise FileNotFoundError(f"No LFQ results file found in {self.directory}")
        return SageLfqResults.from_file(self.lfq_path)

    def get_fragment_results(self) -> SageFragmentResults:
        if self.fragment_matches_path is None:
            raise FileNotFoundError(f"No fragment matches file found in {self.directory}")
        return SageFragmentResults.from_file(self.fragment_matches_path)

    def get_file_reader(self, filename: str) -> spx.MzmlReader | spx.DReader:
        config = self.config
        for file_info in config.mzml_paths:
            path = Path(file_info)
            if path.name != filename:
                continue
            if not path.exists():
                raise FileNotFoundError(f"Raw file {path} not found")
            if path.suffix.lower() in {".mzml", ".gz"}:
                return spx.MzmlReader(str(path))
            elif path.suffix.lower() == ".d":
                return spx.DReader(str(path))
            else:
                raise ValueError(f"Unsupported file format: {path.suffix}")

        raise FileNotFoundError(f"No raw file matching '{filename}' found in config.mzml_paths")
