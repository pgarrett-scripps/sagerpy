from pathlib import Path

import polars as pl
import pytest

from sagerpy.lfq import SageLfqResults


def test_from_file_loads_6_rows(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert len(lfq) == 6


def test_df_has_peptide_column(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert "peptide" in lfq.df.columns


def test_sample_columns_count(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert len(lfq.sample_columns) == 4


def test_sample_columns_end_with_mzml_gz(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert all(col.endswith(".mzML.gz") for col in lfq.sample_columns)


def test_filter_q_one_returns_all_rows(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert len(lfq.filter_q(1.0)) == 6


def test_filter_q_zero_returns_fewer_rows(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    assert len(lfq.filter_q(0.0)) < 6


def test_to_long_row_count(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    long_df = lfq.to_long()
    assert len(long_df) == 6 * 4


def test_to_long_has_peptide_column(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    long_df = lfq.to_long()
    assert "peptide" in long_df.columns


def test_to_long_has_sample_column(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    long_df = lfq.to_long()
    assert "sample" in long_df.columns


def test_to_long_has_intensity_column(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    long_df = lfq.to_long()
    assert "intensity" in long_df.columns


def test_unique_peptides_returns_series(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    result = lfq.unique_peptides(q=1.0)
    assert isinstance(result, pl.Series)


def test_unique_proteins_returns_series(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    result = lfq.unique_proteins(q=1.0)
    assert isinstance(result, pl.Series)


def test_unique_proteins_no_semicolons(lfq_path: Path) -> None:
    lfq = SageLfqResults.from_file(lfq_path)
    proteins = lfq.unique_proteins(q=1.0)
    assert not any(";" in p for p in proteins.to_list())
