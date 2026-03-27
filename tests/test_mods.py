import pytest

from sagerpy.mods import (
    ModKey,
    ModPosition,
    StaticMod,
    VariableMod,
    parse_static_mods,
    parse_variable_mods,
)


# --- ModKey.parse ---


def test_modkey_parse_anywhere_residue() -> None:
    key = ModKey.parse("K")
    assert key == ModKey(residue="K", position=ModPosition.ANYWHERE)


def test_modkey_parse_peptide_nterm() -> None:
    key = ModKey.parse("^M")
    assert key == ModKey(residue="M", position=ModPosition.PEPTIDE_NTERM)


def test_modkey_parse_peptide_cterm() -> None:
    key = ModKey.parse("$K")
    assert key == ModKey(residue="K", position=ModPosition.PEPTIDE_CTERM)


def test_modkey_parse_protein_nterm() -> None:
    key = ModKey.parse("[")
    assert key == ModKey(residue=None, position=ModPosition.PROTEIN_NTERM)


def test_modkey_parse_protein_cterm() -> None:
    key = ModKey.parse("]")
    assert key == ModKey(residue=None, position=ModPosition.PROTEIN_CTERM)


# --- Round-trip str(ModKey.parse(k)) == k ---


@pytest.mark.parametrize("key_str", ["K", "^M", "$K", "[", "]"])
def test_modkey_roundtrip(key_str: str) -> None:
    assert str(ModKey.parse(key_str)) == key_str


# --- ModKey.parse error cases ---


def test_modkey_parse_empty_raises() -> None:
    with pytest.raises(ValueError, match="Empty modification key"):
        ModKey.parse("")


def test_modkey_parse_multi_char_raises() -> None:
    with pytest.raises(ValueError, match="Invalid modification key"):
        ModKey.parse("KK")


# --- parse_static_mods ---


def test_parse_static_mods_returns_one_entry() -> None:
    mods = parse_static_mods({"C": 57.021})
    assert len(mods) == 1


def test_parse_static_mods_entry_type() -> None:
    mods = parse_static_mods({"C": 57.021})
    assert isinstance(mods[0], StaticMod)


def test_parse_static_mods_residue() -> None:
    mods = parse_static_mods({"C": 57.021})
    assert mods[0].key.residue == "C"


def test_parse_static_mods_mass() -> None:
    mods = parse_static_mods({"C": 57.021})
    assert mods[0].mass == pytest.approx(57.021)


# --- parse_variable_mods ---


def test_parse_variable_mods_list_returns_two_entries() -> None:
    mods = parse_variable_mods({"M": [15.9949, 31.9898]})
    assert len(mods) == 2


def test_parse_variable_mods_list_entry_types() -> None:
    mods = parse_variable_mods({"M": [15.9949, 31.9898]})
    assert all(isinstance(m, VariableMod) for m in mods)


def test_parse_variable_mods_scalar_promoted_to_list() -> None:
    mods = parse_variable_mods({"K": 42.0})
    assert len(mods) == 1


def test_parse_variable_mods_scalar_entry_type() -> None:
    mods = parse_variable_mods({"K": 42.0})
    assert isinstance(mods[0], VariableMod)
