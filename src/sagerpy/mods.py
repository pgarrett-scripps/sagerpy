from dataclasses import dataclass
from enum import StrEnum


class ModPosition(StrEnum):
    ANYWHERE = "anywhere"
    PEPTIDE_NTERM = "peptide_nterm"
    PEPTIDE_CTERM = "peptide_cterm"
    PROTEIN_NTERM = "protein_nterm"
    PROTEIN_CTERM = "protein_cterm"


_POSITION_PREFIX: dict[str, ModPosition] = {
    "^": ModPosition.PEPTIDE_NTERM,
    "$": ModPosition.PEPTIDE_CTERM,
    "[": ModPosition.PROTEIN_NTERM,
    "]": ModPosition.PROTEIN_CTERM,
}


@dataclass(frozen=True, slots=True)
class ModKey:
    """Parsed representation of a Sage modification key string."""

    residue: str | None  # None means any residue at that terminus
    position: ModPosition

    @classmethod
    def parse(cls, key: str) -> "ModKey":
        if not key:
            raise ValueError("Empty modification key")

        prefix = key[0]
        if prefix in _POSITION_PREFIX:
            position = _POSITION_PREFIX[prefix]
            residue = key[1] if len(key) > 1 else None
            return cls(residue=residue, position=position)

        if len(key) == 1 and key.isalpha():
            return cls(residue=key, position=ModPosition.ANYWHERE)

        raise ValueError(f"Invalid modification key: {key!r}")

    def __str__(self) -> str:
        prefix = {v: k for k, v in _POSITION_PREFIX.items()}.get(self.position, "")
        return f"{prefix}{self.residue or ''}"


@dataclass(frozen=True, slots=True)
class StaticMod:
    key: ModKey
    mass: float

    @classmethod
    def parse(cls, key: str, mass: float) -> "StaticMod":
        return cls(key=ModKey.parse(key), mass=mass)

    def __str__(self) -> str:
        return f"StaticMod({self.key}, {self.mass:+.4f})"


@dataclass(frozen=True, slots=True)
class VariableMod:
    key: ModKey
    mass: float

    @classmethod
    def parse(cls, key: str, mass: float) -> "VariableMod":
        return cls(key=ModKey.parse(key), mass=mass)

    def __str__(self) -> str:
        return f"VariableMod({self.key}, {self.mass:+.4f})"


def parse_static_mods(d: dict[str, float]) -> list[StaticMod]:
    return [StaticMod.parse(k, v) for k, v in d.items()]


def parse_variable_mods(d: dict[str, float | list[float]]) -> list[VariableMod]:
    mods = []
    for k, v in d.items():
        masses = v if isinstance(v, list) else [v]
        for mass in masses:
            mods.append(VariableMod.parse(k, mass))
    return mods
