from pathlib import Path

import polars as pl
import pytest

from sagerpy.psm import SagePsmResults


def test_from_file_loads_100_rows(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    assert len(psm) == 100


def test_df_has_psm_id_column(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    assert "psm_id" in psm.df.columns


def test_targets_plus_decoys_equals_total(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    assert len(psm.targets()) + len(psm.decoys()) == 100


def test_targets_label_is_one(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    assert psm.targets().df["label"].unique().to_list() == [1]


def test_filter_spectrum_q_threshold(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    filtered = psm.filter_spectrum_q(0.01)
    assert (filtered.df["spectrum_q"] <= 0.01).all()


def test_filter_rank_one(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    filtered = psm.filter_rank(1)
    assert (filtered.df["rank"] == 1).all()


def test_filter_charge_range(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    filtered = psm.filter_charge(2, 4)
    assert filtered.df["charge"].is_between(2, 4).all()


def test_filter_missed_cleavages_zero(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    filtered = psm.filter_missed_cleavages(0)
    assert (filtered.df["missed_cleavages"] == 0).all()


def test_chained_targets_spectrum_q_subset(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    chained = psm.targets().filter_spectrum_q(0.01)
    assert len(chained) <= len(psm.targets())


def test_unique_peptides_returns_series(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    result = psm.unique_peptides()
    assert isinstance(result, pl.Series)


def test_unique_proteins_returns_series(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    result = psm.unique_proteins()
    assert isinstance(result, pl.Series)


def test_unique_proteins_no_semicolons(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    proteins = psm.unique_proteins()
    assert not any(";" in p for p in proteins.to_list())


def test_by_filename_returns_dict(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    result = psm.by_filename()
    assert isinstance(result, dict)


def test_by_filename_values_are_psm_results(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    result = psm.by_filename()
    assert all(isinstance(v, SagePsmResults) for v in result.values())


def test_summary_has_required_keys(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    s = psm.summary()
    expected_keys = {
        "total_psms",
        "target_psms",
        "psms_at_spectrum_q",
        "unique_peptides_at_peptide_q",
        "unique_proteins_at_protein_q",
    }
    assert expected_keys == set(s.keys())


def test_summary_total_psms_is_100(psm_path: Path) -> None:
    psm = SagePsmResults.from_file(psm_path)
    assert psm.summary()["total_psms"] == 100
