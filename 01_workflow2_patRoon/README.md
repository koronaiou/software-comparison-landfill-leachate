# Workflow 2 — patRoon + SIRIUS

## Pipeline order

```
1. fix_mona_precursor.py   → one-time fix of the curated MoNA MSP library
2. landfill_leachate_patRoon.R     → Script 1: full patRoon 3.0 Sets workflow → merged "final" table
3. nta_data_analysis.R     → Script 2: scoring, ID levels, dedup, export
```

---

## `fix_mona_precursor.py`

Adds missing `Precursor_type`/`PrecursorMZ` fields to the curated MoNA spectral library, derived from `Ion_mode` + `ExactMass` (`[M+H]+`/ExactMass+1.007276 for positive, `[M-H]-`/ExactMass−1.007276 for negative). Required because patRoon's `loadMSLibrary()` needs these fields for spectral matching, but the curation step upstream doesn't add them. Records that already have `Precursor_type` are left untouched.

- **Input:** `MoNA_curated.msp` (output of an earlier curation notebook, not in this repo)
- **Output:** `MoNA_curated_with_precursor.msp` — this is the file `landfill_leachate_patRoon.R` actually loads; the raw curated file is never edited in place
- **Run:** edit `input_msp`/`output_msp` at the top, then `python fix_mona_precursor.py`
- **Dependencies:** none — standard library only (`re`, `os`)

## `landfill_leachate_patRoon.R` (Script 1)

Full patRoon 3.0 Sets workflow (positive + negative combined) from raw mzML through to a merged annotation table: XCMS feature finding → grouping/filtering → MS² peak lists → SIRIUS 6 formula generation (via a custom wrapper, `generateFormulasSIRIUS6()` — patRoon 3.0's built-in caller doesn't support SIRIUS 6's output format) → MetFrag/PubChemLite + PubChem fallback → MoNA library search → merged into `final` with quality flags (`formula_match_SIRIUS`, `tools_agree`, `possible_isomer`). Saves `final` (RDS + CSV) plus all intermediate patRoon objects.

- **Run once** — expensive (SIRIUS/MetFrag can take hours); rerun only if raw data or upstream parameters change.
- **Known issue:** a diagnostic `message()` line (~531) references an undefined variable (`compounds_MF`); either delete that line or replace it with a group count over `compounds_lite` + `compounds_pubchem`, since `compounds_pubchem` may not exist if every group got a PubChemLite hit.
- **Note:** file also contains a leftover dead-code block after `#####To be deleted#######` (an older, superseded ID-level/export routine) — safe to delete, `nta_data_analysis.R` replaces it.

## `nta_data_analysis.R` (Script 2)

Loads `final` from Script 1, recalculates fragment matching at a strict 5 ppm tolerance (`fragScore_norm_5ppm`, always using `annotatedPeakList(..., index = 1)` — the top-scoring candidate, not the group-position index), assigns Schymanski (2014) confidence levels, deduplicates (InChIKey14 / SMILES / formula, within a 1-minute RT bin), and exports final CSVs (`NTA_final_results.csv`, `NTA_high_confidence_unique.csv`, `NTA_level2a.csv`, `NTA_level2b.csv`, `NTA_summary_statistics.csv`).

- **Cheap to rerun** — pure `data.table` logic, no new annotation. This is where you iterate on thresholds (`FRAG_THRESHOLD`, `RT_BIN_WIDTH`, set at the top of the file).

---

## Dependencies

**R (Script 1 + 2):**
```r
install.packages("data.table")
# patRoon, xcms, BiocParallel — install via patRoon's own installer:
# https://github.com/rickhelmus/patRoon
```

**Python (`fix_mona_precursor.py`):** none — standard library only.

**External tools required to run Script 1** (not included in this repo — see note below):
- SIRIUS 6.3.7 (academic license), logged in via `sirius login` before running
- MetFrag CLI (`MetFragCommandLine-2.6.11.jar`)
- ProteoWizard (mzML conversion, used upstream of this script)

---

## Not included in this repo (by design)

The following are large third-party files or machine-specific config, intentionally excluded rather than committed:

| Item | Why excluded | Where to get it |
|---|---|---|
| `PubChemLite_exposomics_20260424.csv` | Large third-party database export | [PubChemLite on Zenodo](https://zenodo.org/communities/pubchemlite) — note the version/date in the filename you use |
| MetFrag CLI jar | Third-party tool binary | [MetFrag download page](https://ipb-halle.github.io/MetFrag/projects/metfragcl/) |
| Raw MoNA MSP export | Large third-party database export | [MoNA (MassBank of North America)](https://mona.fiehnlab.ucdavis.edu/downloads) |
| `.Rprofile` / tool-path config | Machine-specific paths (`patRoon.path.SIRIUS`, `patRoon.path.MetFragCL`, `patRoon.path.pwiz`, `patRoon.path.MetFragPubChemLite`) | Set locally per the `options(...)` lines commented at the top of `landfill_leachate_patRoon.R` |

If someone else needs to reproduce this pipeline, they'll need to source these four themselves and point the `options(patRoon.path.*)` calls (and the `input_msp`/`workPath` variables) at their own local copies.
