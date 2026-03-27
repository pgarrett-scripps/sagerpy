from pathlib import Path
import math

import polars as pl
import pytest

from sagerpy.fragments import SageFragmentResults


def test_from_file_loads_621_rows(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert len(frags) == 621


def test_df_has_psm_id_column(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert "psm_id" in frags.df.columns


def test_df_has_fragment_type_column(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert "fragment_type" in frags.df.columns


def test_df_has_fragment_mz_calculated_column(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert "fragment_mz_calculated" in frags.df.columns


def test_df_has_fragment_intensity_column(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert "fragment_intensity" in frags.df.columns


def test_filter_psm_returns_matching_rows(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    first_psm_id = frags.df["psm_id"][0]
    result = frags.filter_psm(first_psm_id)
    assert len(result) > 0


def test_filter_psm_all_rows_match_id(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    first_psm_id = frags.df["psm_id"][0]
    result = frags.filter_psm(first_psm_id)
    assert (result.df["psm_id"] == first_psm_id).all()


def test_filter_psm_nonexistent_returns_empty(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.filter_psm(999_999_999)
    assert len(result) == 0


def test_filter_psm_nonexistent_returns_fragment_results(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.filter_psm(999_999_999)
    assert isinstance(result, SageFragmentResults)


def test_filter_type_b_all_b(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.filter_type("b")
    assert (result.df["fragment_type"] == "b").all()


def test_filter_type_y_all_y(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.filter_type("y")
    assert (result.df["fragment_type"] == "y").all()


def test_filter_type_b_plus_y_equals_total(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert len(frags.filter_type("b")) + len(frags.filter_type("y")) == 621


def test_filter_charge_all_match(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.filter_charge(1)
    assert (result.df["fragment_charge"] == 1).all()


def test_with_ppm_error_adds_column(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.with_ppm_error()
    assert "ppm_error" in result.df.columns


def test_with_ppm_error_values_are_finite(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    result = frags.with_ppm_error()
    assert result.df["ppm_error"].is_finite().all()


def test_with_ppm_error_original_unchanged(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    frags.with_ppm_error()
    assert "ppm_error" not in frags.df.columns


def test_repr_contains_row_count(frag_path: Path) -> None:
    frags = SageFragmentResults.from_file(frag_path)
    assert "621" in repr(frags)
