import json
from dataclasses import dataclass
from pathlib import Path

from .mods import StaticMod, VariableMod, parse_static_mods, parse_variable_mods

SAGE_MATCHED_FRAGMENT_FILE_PREFIX = "matched_fragments.sage"
SAGE_RESULTS_PREFIX = "results.sage"
SAGE_CONFIG = "results.json"
SAGE_LFQ_PREFIX = "lfq.sage"


@dataclass(frozen=True, slots=True)
class Enzyme:
    missed_cleavages: int
    min_len: int
    max_len: int
    cleave_at: str
    restrict: str | None
    c_terminal: bool
    semi_enzymatic: bool

    @classmethod
    def from_dict(cls, d: dict) -> "Enzyme":
        return cls(
            missed_cleavages=d["missed_cleavages"],
            min_len=d["min_len"],
            max_len=d["max_len"],
            cleave_at=d["cleave_at"],
            restrict=d.get("restrict"),
            c_terminal=d["c_terminal"],
            semi_enzymatic=d["semi_enzymatic"],
        )


@dataclass(frozen=True, slots=True)
class Database:
    bucket_size: int
    enzyme: Enzyme
    fragment_min_mz: float
    fragment_max_mz: float
    peptide_min_mass: float
    peptide_max_mass: float
    ion_kinds: tuple[str, ...]
    min_ion_index: int
    static_mods: tuple[StaticMod, ...]
    variable_mods: tuple[VariableMod, ...]
    max_variable_mods: int
    decoy_tag: str
    generate_decoys: bool
    fasta: Path

    @classmethod
    def from_dict(cls, d: dict) -> "Database":
        return cls(
            bucket_size=d["bucket_size"],
            enzyme=Enzyme.from_dict(d["enzyme"]),
            fragment_min_mz=d["fragment_min_mz"],
            fragment_max_mz=d["fragment_max_mz"],
            peptide_min_mass=d["peptide_min_mass"],
            peptide_max_mass=d["peptide_max_mass"],
            ion_kinds=tuple(d["ion_kinds"]),
            min_ion_index=d["min_ion_index"],
            static_mods=tuple(parse_static_mods(d.get("static_mods", {}))),
            variable_mods=tuple(parse_variable_mods(d.get("variable_mods", {}))),
            max_variable_mods=d["max_variable_mods"],
            decoy_tag=d["decoy_tag"],
            generate_decoys=d["generate_decoys"],
            fasta=Path(d["fasta"]),
        )


@dataclass(frozen=True, slots=True)
class TmtSettings:
    level: int
    sn: bool

    @classmethod
    def from_dict(cls, d: dict) -> "TmtSettings":
        return cls(level=d["level"], sn=d["sn"])


@dataclass(frozen=True, slots=True)
class LfqSettings:
    peak_scoring: str
    integration: str
    spectral_angle: float
    ppm_tolerance: float
    combine_charge_states: bool

    @classmethod
    def from_dict(cls, d: dict) -> "LfqSettings":
        return cls(
            peak_scoring=d["peak_scoring"],
            integration=d["integration"],
            spectral_angle=d["spectral_angle"],
            ppm_tolerance=d["ppm_tolerance"],
            combine_charge_states=d["combine_charge_states"],
        )


@dataclass(frozen=True, slots=True)
class Quant:
    tmt: str | None
    tmt_settings: TmtSettings
    lfq: bool
    lfq_settings: LfqSettings | None

    @classmethod
    def from_dict(cls, d: dict) -> "Quant":
        return cls(
            tmt=d.get("tmt"),
            tmt_settings=TmtSettings.from_dict(d["tmt_settings"]),
            lfq=d.get("lfq", False),
            lfq_settings=LfqSettings.from_dict(d["lfq_settings"]) if d.get("lfq_settings") else None,
        )


@dataclass(frozen=True, slots=True)
class Tolerance:
    """Either ppm or da tolerance as [low, high]."""

    ppm: tuple[float, float] | None = None
    da: tuple[float, float] | None = None

    @classmethod
    def from_dict(cls, d: dict) -> "Tolerance":
        ppm = tuple(d["ppm"]) if "ppm" in d else None
        da = tuple(d["da"]) if "da" in d else None
        return cls(ppm=ppm, da=da)


@dataclass(frozen=True, slots=True)
class SageConfig:
    version: str
    database: Database
    quant: Quant
    precursor_tol: Tolerance
    fragment_tol: Tolerance
    precursor_charge: tuple[int, int]
    isotope_errors: tuple[int, int]
    deisotope: bool
    chimera: bool
    wide_window: bool
    min_peaks: int
    max_peaks: int
    max_fragment_charge: int | None
    min_matched_peaks: int
    report_psms: int
    predict_rt: bool
    mzml_paths: tuple[Path, ...]
    output_paths: tuple[Path, ...]

    @classmethod
    def from_dict(cls, d: dict) -> "SageConfig":
        return cls(
            version=d["version"],
            database=Database.from_dict(d["database"]),
            quant=Quant.from_dict(d["quant"]),
            precursor_tol=Tolerance.from_dict(d["precursor_tol"]),
            fragment_tol=Tolerance.from_dict(d["fragment_tol"]),
            precursor_charge=tuple(d["precursor_charge"]),
            isotope_errors=tuple(d["isotope_errors"]),
            deisotope=d["deisotope"],
            chimera=d["chimera"],
            wide_window=d["wide_window"],
            min_peaks=d["min_peaks"],
            max_peaks=d["max_peaks"],
            max_fragment_charge=d.get("max_fragment_charge"),
            min_matched_peaks=d["min_matched_peaks"],
            report_psms=d["report_psms"],
            predict_rt=d["predict_rt"],
            mzml_paths=tuple(Path(p) for p in d.get("mzml_paths", [])),
            output_paths=tuple(Path(p) for p in d.get("output_paths", [])),
        )

    @classmethod
    def from_file(cls, path: str | Path) -> "SageConfig":
        with open(path) as f:
            return cls.from_dict(json.load(f))

    @classmethod
    def from_string(cls, s: str) -> "SageConfig":
        return cls.from_dict(json.loads(s))

    def to_dict(self) -> dict:
        """Round-trip back to a JSON-serializable dict."""
        return {
            "version": self.version,
            "database": {
                "bucket_size": self.database.bucket_size,
                "enzyme": {
                    "missed_cleavages": self.database.enzyme.missed_cleavages,
                    "min_len": self.database.enzyme.min_len,
                    "max_len": self.database.enzyme.max_len,
                    "cleave_at": self.database.enzyme.cleave_at,
                    "restrict": self.database.enzyme.restrict,
                    "c_terminal": self.database.enzyme.c_terminal,
                    "semi_enzymatic": self.database.enzyme.semi_enzymatic,
                },
                "fragment_min_mz": self.database.fragment_min_mz,
                "fragment_max_mz": self.database.fragment_max_mz,
                "peptide_min_mass": self.database.peptide_min_mass,
                "peptide_max_mass": self.database.peptide_max_mass,
                "ion_kinds": list(self.database.ion_kinds),
                "min_ion_index": self.database.min_ion_index,
                "static_mods": _static_mods_to_dict(self.database.static_mods),
                "variable_mods": _variable_mods_to_dict(self.database.variable_mods),
                "max_variable_mods": self.database.max_variable_mods,
                "decoy_tag": self.database.decoy_tag,
                "generate_decoys": self.database.generate_decoys,
                "fasta": str(self.database.fasta),
            },
            "quant": {
                "tmt": self.quant.tmt,
                "tmt_settings": {"level": self.quant.tmt_settings.level, "sn": self.quant.tmt_settings.sn},
                "lfq": self.quant.lfq,
                "lfq_settings": {
                    "peak_scoring": self.quant.lfq_settings.peak_scoring,
                    "integration": self.quant.lfq_settings.integration,
                    "spectral_angle": self.quant.lfq_settings.spectral_angle,
                    "ppm_tolerance": self.quant.lfq_settings.ppm_tolerance,
                    "combine_charge_states": self.quant.lfq_settings.combine_charge_states,
                }
                if self.quant.lfq_settings
                else None,
            },
            "precursor_tol": _tol_to_dict(self.precursor_tol),
            "fragment_tol": _tol_to_dict(self.fragment_tol),
            "precursor_charge": list(self.precursor_charge),
            "isotope_errors": list(self.isotope_errors),
            "deisotope": self.deisotope,
            "chimera": self.chimera,
            "wide_window": self.wide_window,
            "min_peaks": self.min_peaks,
            "max_peaks": self.max_peaks,
            "max_fragment_charge": self.max_fragment_charge,
            "min_matched_peaks": self.min_matched_peaks,
            "report_psms": self.report_psms,
            "predict_rt": self.predict_rt,
            "mzml_paths": [str(p) for p in self.mzml_paths],
            "output_paths": [str(p) for p in self.output_paths],
        }

    def to_file(self, path: str | Path) -> None:
        with open(path, "w") as f:
            json.dump(self.to_dict(), f, indent=2)


def _tol_to_dict(tol: "Tolerance") -> dict[str, list[float]]:
    if tol.ppm is not None:
        return {"ppm": list(tol.ppm)}
    assert tol.da is not None
    return {"da": list(tol.da)}


def _static_mods_to_dict(mods: tuple[StaticMod, ...]) -> dict[str, float]:
    return {str(m.key): m.mass for m in mods}


def _variable_mods_to_dict(mods: tuple[VariableMod, ...]) -> dict[str, list[float]]:
    out: dict[str, list[float]] = {}
    for m in mods:
        out.setdefault(str(m.key), []).append(m.mass)
    return out
