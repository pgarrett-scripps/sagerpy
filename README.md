# sagerpy

[![PyPI](https://img.shields.io/pypi/v/sagerpy)](https://pypi.org/project/sagerpy/)
[![Python](https://img.shields.io/pypi/pyversions/sagerpy)](https://pypi.org/project/sagerpy/)

Python library for parsing and working with [Sage](https://github.com/lazear/sage) proteomics search engine results.

sagerpy provides typed dataclasses for Sage output files (PSMs, LFQ, matched fragments, configuration) and utilities for peptide annotation, modification handling, and variable-mod isoform enumeration.

## Install

```bash
pip install sagerpy
```

Or with [uv](https://docs.astral.sh/uv/):

```bash
uv add sagerpy
```

## Quick start

```python
from sagerpy import SageResults

results = SageResults("/path/to/sage_output")

# Parse the Sage config (results.json)
config = results.config
print(config.database.enzyme.cleave_at)       # "KR"
print(config.database.static_mods)             # (StaticMod(C, +57.0215), ...)
print(config.database.variable_mods)           # (VariableMod(M, +15.9949), ...)

# Load PSM results
psms = results.get_psm_results()
print(psms.summary())
# {'total_psms': 50000, 'target_psms': 42000, 'psms_at_spectrum_q': 38000, ...}

# Filter and explore
targets = psms.filter_spectrum_q(0.01).targets()
print(f"{len(targets)} target PSMs at 1% spectrum FDR")
print(targets.unique_peptides())
print(targets.unique_proteins())

# Group by raw file
for filename, file_psms in targets.by_filename().items():
    print(filename, len(file_psms))
```

## Modules

### Results loading (`SageResults`)

Entry point for a Sage output directory. Automatically finds `results.sage.tsv`/`.parquet`, `lfq.sage.tsv`/`.parquet`, `matched_fragments.sage.tsv`/`.parquet`, and `results.json`.

```python
results = SageResults("/path/to/sage_output")

psms = results.get_psm_results()          # -> SagePsmResults
lfq = results.get_lfq_results()           # -> SageLfqResults
frags = results.get_fragment_results()    # -> SageFragmentResults
config = results.config                    # -> SageConfig
reader = results.get_file_reader("run1.mzML")  # -> MzmlReader
```

### PSM results (`SagePsmResults`)

Chainable filtering API over the Sage PSM table (backed by a Polars DataFrame):

```python
psms = results.get_psm_results()

filtered = (
    psms
    .filter_spectrum_q(0.01)
    .filter_rank(1)
    .filter_charge(min_z=2, max_z=4)
    .targets()
)
```

### LFQ results (`SageLfqResults`)

```python
lfq = results.get_lfq_results()
print(lfq.sample_columns)         # ["sample1.mzML", "sample2.mzML", ...]
long_df = lfq.filter_q(0.01).to_long()   # melt to (peptide, sample, intensity)
```

### Fragment results (`SageFragmentResults`)

```python
frags = results.get_fragment_results()
psm_frags = frags.filter_psm(42).filter_type("b").with_ppm_error()
```

### Configuration (`SageConfig`)

Typed, frozen dataclass tree mirroring Sage's `results.json`:

```python
config = SageConfig.from_file("results.json")
config.database.enzyme          # Enzyme(missed_cleavages=2, cleave_at='KR', ...)
config.database.static_mods     # (StaticMod(C, +57.0215), ...)
config.database.variable_mods   # (VariableMod(M, +15.9949), ...)
config.precursor_tol            # Tolerance(ppm=(-10.0, 10.0))
config.to_file("modified.json") # round-trip back to JSON
```

### Modification parsing (`ModKey`, `StaticMod`, `VariableMod`)

Parse Sage's modification key format (`C`, `^` for N-term, `$` for C-term, etc.):

```python
from sagerpy import ModKey, parse_static_mods, parse_variable_mods

key = ModKey.parse("C")     # ModKey(residue='C', position=ANYWHERE)
key = ModKey.parse("^")     # ModKey(residue=None, position=PEPTIDE_NTERM)

static = parse_static_mods({"C": 57.0215})
variable = parse_variable_mods({"M": [15.9949]})
```

### Peptide annotation

Convert Sage peptide strings to ProForma notation and enumerate variable modification isoforms:

```python
from sagerpy import annotate_sage_peptide, generate_variable_mod_isoforms

# Convert inline static mods to ProForma prefix notation
proforma = annotate_sage_peptide("PEPTC[+57.021]IDE", static_mods)
# -> "<[+57.021]@C>PEPTCIDE"

# Enumerate all isoforms with the same mod composition
isoforms = generate_variable_mod_isoforms(proforma_peptide, variable_mods)
# -> ["PEPS[+79.966]TIDE", "PEPT[+79.966]IDE", ...]
```

## Requirements

- Python >= 3.12

## License

MIT
