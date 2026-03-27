from pathlib import Path

import pytest

from sagerpy.config import SageConfig


def test_from_file_returns_sage_config(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert isinstance(config, SageConfig)


def test_version(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert config.version == "0.14.6"


def test_enzyme_cleave_at(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert config.database.enzyme.cleave_at == "R"


def test_enzyme_missed_cleavages(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert config.database.enzyme.missed_cleavages == 2


def test_quant_lfq_true(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert config.quant.lfq is True


def test_precursor_tol_ppm(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert config.precursor_tol.ppm == (-10.0, 10.0)


def test_variable_mods_non_empty(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert len(config.database.variable_mods) > 0


def test_mzml_paths_count(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert len(config.mzml_paths) == 4


def test_round_trip(config_path: Path) -> None:
    config = SageConfig.from_file(config_path)
    assert SageConfig.from_dict(config.to_dict()) == config
