from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"


@pytest.fixture
def psm_path() -> Path:
    return DATA / "results.sage.tsv"


@pytest.fixture
def lfq_path() -> Path:
    return DATA / "lfq.tsv"


@pytest.fixture
def frag_path() -> Path:
    return DATA / "matched_fragments.sage.tsv"


@pytest.fixture
def config_path() -> Path:
    return DATA / "results.json"


@pytest.fixture
def results_dir() -> Path:
    return DATA
