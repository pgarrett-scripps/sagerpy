from pathlib import Path

import pytest

from sagerpy.config import SageConfig
from sagerpy.fragments import SageFragmentResults
from sagerpy.lfq import SageLfqResults
from sagerpy.psm import SagePsmResults
from sagerpy.results import SageResults


def test_results_path_exists(results_dir: Path) -> None:
    assert SageResults(results_dir).results_path.exists() is True


def test_config_path_exists(results_dir: Path) -> None:
    assert SageResults(results_dir).config_path.exists() is True


def test_fragment_matches_path_is_not_none(results_dir: Path) -> None:
    assert SageResults(results_dir).fragment_matches_path is not None


def test_get_psm_results_returns_psm_results(results_dir: Path) -> None:
    result = SageResults(results_dir).get_psm_results()
    assert isinstance(result, SagePsmResults)


def test_get_psm_results_has_rows(results_dir: Path) -> None:
    result = SageResults(results_dir).get_psm_results()
    assert len(result) > 0


def test_get_lfq_results_via_direct_path(lfq_path: Path) -> None:
    result = SageLfqResults.from_file(lfq_path)
    assert isinstance(result, SageLfqResults)
    assert len(result) > 0


def test_get_fragment_results_returns_fragment_results(results_dir: Path) -> None:
    result = SageResults(results_dir).get_fragment_results()
    assert isinstance(result, SageFragmentResults)


def test_get_fragment_results_has_rows(results_dir: Path) -> None:
    result = SageResults(results_dir).get_fragment_results()
    assert len(result) > 0


def test_config_property_returns_sage_config(results_dir: Path) -> None:
    config = SageResults(results_dir).config
    assert isinstance(config, SageConfig)


def test_nonexistent_directory_results_path_raises() -> None:
    with pytest.raises(FileNotFoundError):
        SageResults(Path("/nonexistent")).results_path


def test_tmp_directory_get_lfq_results_raises() -> None:
    with pytest.raises(FileNotFoundError):
        SageResults(Path("/tmp")).get_lfq_results()


def test_context_manager_returns_sage_results(results_dir: Path) -> None:
    with SageResults(results_dir) as results:
        assert isinstance(results, SageResults)


def test_get_lfq_df_returns_dataframe(results_dir: Path) -> None:
    import polars as pl

    df = SageResults(results_dir).get_lfq_df()
    assert isinstance(df, pl.DataFrame)
    assert len(df) > 0


def test_lfq_path_resolves(results_dir: Path) -> None:
    path = SageResults(results_dir).lfq_path
    assert path is not None
    assert path.exists()
