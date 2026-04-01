from collections import Counter
from itertools import combinations as iter_combinations
from itertools import product as itertools_product

import peptacular.sequence as seq

from .mods import ModPosition, StaticMod, VariableMod


def _normalize_mass_str(mass_str: str) -> str:
    """Strip leading '+' so '+56.026215' and '56.026215' compare equal."""
    return mass_str.lstrip("+")


def _static_mod_proforma_str(mod: StaticMod) -> str:
    """Return the ProForma fixed mod string, e.g. '[57.0215]@C' or '[304.207]@N-term'."""
    mass = mod.mass
    match mod.key.position:
        case ModPosition.ANYWHERE:
            return f"[+{mass}]@{mod.key.residue}"
        case ModPosition.PEPTIDE_NTERM | ModPosition.PROTEIN_NTERM:
            residue = mod.key.residue or ""
            return f"[+{mass}]@N-term" if not residue else f"[+{mass}]@N-term:{residue}"
        case ModPosition.PEPTIDE_CTERM | ModPosition.PROTEIN_CTERM:
            residue = mod.key.residue or ""
            return f"[+{mass}]@C-term" if not residue else f"[+{mass}]@C-term:{residue}"


def annotate_sage_peptide(peptide: str, static_mods: list[StaticMod] | tuple[StaticMod, ...]) -> str:
    """Convert a Sage peptide string to ProForma notation with static mods as prefix tags.

    Sage encodes static mods inline (e.g. C+57.021), but ProForma represents them as
    fixed modification prefix tags. This strips inline static mod masses and appends the
    corresponding ProForma fixed mod declarations.
    """
    if not static_mods:
        return peptide

    ann = seq.parse(peptide)
    sequence = ann.stripped_sequence

    static_residue_masses: dict[str, set[str]] = {}
    static_nterm_masses: set[str] = set()
    static_cterm_masses: set[str] = set()

    for mod in static_mods:
        mass_str = str(mod.mass)
        if mod.key.position == ModPosition.ANYWHERE and mod.key.residue:
            static_residue_masses.setdefault(mod.key.residue, set()).add(mass_str)
        elif mod.key.position in (ModPosition.PEPTIDE_NTERM, ModPosition.PROTEIN_NTERM):
            static_nterm_masses.add(mass_str)
        elif mod.key.position in (ModPosition.PEPTIDE_CTERM, ModPosition.PROTEIN_CTERM):
            static_cterm_masses.add(mass_str)

    to_strip: list[tuple[int, str]] = []
    for idx, residue in enumerate(sequence):
        if residue not in static_residue_masses:
            continue
        if idx not in ann.internal_mods:
            continue
        for mass_str in static_residue_masses[residue]:
            for actual_key in ann.internal_mods[idx]._mods:
                if _normalize_mass_str(actual_key) == _normalize_mass_str(mass_str):
                    to_strip.append((idx, actual_key))

    nterm_to_strip: list[str] = []
    if ann.nterm_mods:
        for mass_str in static_nterm_masses:
            for actual_key in ann.nterm_mods._mods:
                if _normalize_mass_str(actual_key) == _normalize_mass_str(mass_str):
                    nterm_to_strip.append(actual_key)

    cterm_to_strip: list[str] = []
    if ann.cterm_mods:
        for mass_str in static_cterm_masses:
            for actual_key in ann.cterm_mods._mods:
                if _normalize_mass_str(actual_key) == _normalize_mass_str(mass_str):
                    cterm_to_strip.append(actual_key)

    seen: set[str] = set()
    for mod in static_mods:
        tag = _static_mod_proforma_str(mod)
        if tag not in seen:
            ann.append_static_mod(tag)
            seen.add(tag)

    for idx, actual_key in to_strip:
        ann.remove_internal_mod_at_index(idx, actual_key)

    for actual_key in nterm_to_strip:
        ann.remove_nterm_mod(actual_key)

    for actual_key in cterm_to_strip:
        ann.remove_cterm_mod(actual_key)

    return ann.serialize()


def _count_var_mods(ann: object, variable_mods: list[VariableMod] | tuple[VariableMod, ...]) -> Counter:
    """Count occurrences of each variable mod mass in the annotation."""
    var_mass_set = {_normalize_mass_str(str(m.mass)) for m in variable_mods}
    counts: Counter = Counter()

    for mods in ann.internal_mods.values():
        for mass_str, count in mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count

    if ann.nterm_mods:
        for mass_str, count in ann.nterm_mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count

    if ann.cterm_mods:
        for mass_str, count in ann.cterm_mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count

    return counts


def _strip_var_mods(ann: object, variable_mods: list[VariableMod] | tuple[VariableMod, ...]) -> str:
    """Remove all variable mod masses from the annotation, leaving static prefixes and bare sequence."""
    var_mass_set = {_normalize_mass_str(str(m.mass)) for m in variable_mods}
    ann = ann.copy()

    for idx in list(ann.internal_mods.keys()):
        for mass_str in list(ann.internal_mods[idx]._mods.keys()):
            if _normalize_mass_str(mass_str) in var_mass_set:
                ann.remove_internal_mod_at_index(idx, mass_str)

    if ann.nterm_mods:
        for mass_str in list(ann.nterm_mods._mods.keys()):
            if _normalize_mass_str(mass_str) in var_mass_set:
                ann.remove_nterm_mod(mass_str)

    if ann.cterm_mods:
        for mass_str in list(ann.cterm_mods._mods.keys()):
            if _normalize_mass_str(mass_str) in var_mass_set:
                ann.remove_cterm_mod(mass_str)

    return ann.serialize()


def _count_mods_in_proforma(proforma: str, var_mass_set: set[str]) -> Counter:
    """Count normalized variable mod masses in a ProForma string."""
    ann = seq.parse(proforma)
    counts: Counter = Counter()
    for mods in ann.internal_mods.values():
        for mass_str, count in mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count
    if ann.nterm_mods:
        for mass_str, count in ann.nterm_mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count
    if ann.cterm_mods:
        for mass_str, count in ann.cterm_mods._mods.items():
            if _normalize_mass_str(mass_str) in var_mass_set:
                counts[_normalize_mass_str(mass_str)] += count
    return counts


def generate_variable_mod_isoforms(
    peptide: str,
    variable_mods: list[VariableMod],
) -> list[str]:
    """
    Generate all peptidoforms with exactly the same variable mod composition as the input.

    Enumerates valid positions for each mod directly — does not use seq.modify().

    Args:
        peptide:       ProForma peptide string with static mods already in prefix notation.
        variable_mods: List of VariableMod objects from SageConfig.database.

    Returns:
        List of ProForma strings, each a valid isoform with identical mod composition.
        The input peptide is always included.
    """
    if not variable_mods:
        return [peptide]

    ann = seq.parse(peptide)
    input_counts = _count_var_mods(ann, variable_mods)

    if not input_counts:
        return [peptide]

    sequence = ann.stripped_sequence

    # Build a map from normalized mass -> VariableMod(s) so we know valid positions
    mod_by_mass: dict[str, list[VariableMod]] = {}
    for mod in variable_mods:
        mass_norm = _normalize_mass_str(str(mod.mass))
        if mass_norm in input_counts:
            mod_by_mass.setdefault(mass_norm, []).append(mod)

    # For each unique var mod mass, find every index in the sequence where it can go
    def valid_positions(mass_norm: str) -> list[int]:
        """Returns sequence indices where this mod mass is allowed."""
        mods = mod_by_mass[mass_norm]
        positions: set[int] = set()
        for mod in mods:
            match mod.key.position:
                case ModPosition.ANYWHERE:
                    if mod.key.residue:
                        positions.update(
                            i for i, aa in enumerate(sequence) if aa == mod.key.residue
                        )
                case ModPosition.PEPTIDE_NTERM | ModPosition.PROTEIN_NTERM:
                    if mod.key.residue is None or sequence[0] == mod.key.residue:
                        positions.add(0)
                case ModPosition.PEPTIDE_CTERM | ModPosition.PROTEIN_CTERM:
                    if mod.key.residue is None or sequence[-1] == mod.key.residue:
                        positions.add(len(sequence) - 1)
        return sorted(positions)

    # For each unique mass, get the count needed and valid positions
    mass_position_combos: dict[str, list[tuple[int, ...]]] = {}
    for mass_norm, count in input_counts.items():
        positions = valid_positions(mass_norm)
        if len(positions) < count:
            return [peptide]
        mass_position_combos[mass_norm] = list(iter_combinations(positions, count))

    # Cross-product across all masses to get all valid (mass, positions) assignments
    mass_order = list(input_counts.keys())
    combo_lists = [mass_position_combos[m] for m in mass_order]

    isoforms: list[str] = []

    for combo in itertools_product(*combo_lists):
        # combo[i] is the tuple of positions for mass_order[i]
        # Check no position is used by two different mods
        all_positions = [pos for positions in combo for pos in positions]
        if len(all_positions) != len(set(all_positions)):
            continue  # position collision between different mod masses

        # Build internal_mods dict: index -> list of (mass_tag, position_type)
        position_assignments: dict[int, list[str]] = {}
        for mass_norm, positions in zip(mass_order, combo):
            mass_tag = f"+{mass_norm}"
            for pos in positions:
                position_assignments.setdefault(pos, []).append(mass_tag)

        # Reconstruct ProForma from bare annotation
        new_ann = seq.parse(_strip_var_mods(ann, variable_mods))
        for idx, mass_tags in position_assignments.items():
            for mass_tag in mass_tags:
                new_ann.append_internal_mod_at_index(idx, mass_tag)

        isoforms.append(new_ann.serialize())

    return isoforms
