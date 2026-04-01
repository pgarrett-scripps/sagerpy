from sagerpy import (
    annotate_sage_peptide,
    generate_variable_mod_isoforms,
    parse_static_mods,
    parse_variable_mods,
)


# --- annotate_sage_peptide ---


def test_annotate_no_static_mods():
    peptide = "PEPT[+79.9663]IDE"
    assert annotate_sage_peptide(peptide, []) == peptide


def test_annotate_strips_static_inline_mod():
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("PEPTC[+57.02146]IDE", static_mods)
    assert result == "<[+57.02146]@C>PEPTCIDE"


def test_annotate_preserves_variable_mod():
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("PEPT[+79.9663]C[+57.02146]IDE", static_mods)
    assert result == "<[+57.02146]@C>PEPT[+79.9663]CIDE"


def test_annotate_multiple_static_mods_both_stripped() -> None:
    static_mods = parse_static_mods({"C": 57.02146, "K": 304.207})
    result = annotate_sage_peptide("PECK[+304.207]C[+57.02146]I[+57.02146]DE", static_mods)
    assert result == "<[+57.02146]@C><[+304.207]@K>PECKCI[+57.02146]DE"


def test_annotate_multiple_occurrences_of_same_residue_all_stripped() -> None:
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("C[+57.02146]PEPTC[+57.02146]IDE", static_mods)
    assert result == "<[+57.02146]@C>CPEPTCIDE"


def test_annotate_static_mod_residue_absent_from_peptide() -> None:
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("PEPTIDE", static_mods)
    assert result == "<[+57.02146]@C>PEPTIDE"


def test_annotate_nterm_static_mod_stripped() -> None:
    static_mods = parse_static_mods({"^P": 304.207})
    result = annotate_sage_peptide("[+304.207]-PEPTIDE", static_mods)
    assert result == "<[+304.207]@N-term:P>PEPTIDE"


def test_annotate_static_and_variable_mod_on_different_residues() -> None:
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("PEC[+57.02146]TM[+15.9949]IDE", static_mods)
    assert result == "<[+57.02146]@C>PECTM[+15.9949]IDE"


def test_annotate_mismatched_inline_mass_leaves_inline_mod_and_adds_prefix() -> None:
    static_mods = parse_static_mods({"C": 57.02146})
    result = annotate_sage_peptide("PEPTC[+42.0]IDE", static_mods)
    assert result == "<[+57.02146]@C>PEPTC[+42.0]IDE"


# --- generate_variable_mod_isoforms ---


def test_generate_no_variable_mods():
    result = generate_variable_mod_isoforms("PEPTIDE", [])
    assert result == ["PEPTIDE"]


def test_generate_no_variable_mod_in_peptide():
    variable_mods = parse_variable_mods({"M": 15.9949})
    result = generate_variable_mod_isoforms("PEPTIDE", variable_mods)
    assert result == ["PEPTIDE"]


def test_generate_single_mod_single_position():
    variable_mods = parse_variable_mods({"M": 15.9949})
    result = generate_variable_mod_isoforms("PEPTM[+15.9949]IDE", variable_mods)
    assert len(result) == 1
    assert "PEPTM[+15.9949]IDE" in result


def test_generate_single_mod_two_positions():
    variable_mods = parse_variable_mods({"M": 15.9949})
    result = generate_variable_mod_isoforms("M[+15.9949]PEPTMIDE", variable_mods)
    assert len(result) == 2
    assert "M[+15.9949]PEPTMIDE" in result
    assert "MPEPTM[+15.9949]IDE" in result
