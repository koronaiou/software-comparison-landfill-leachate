# Non-Target Screening of Landfill Leachate: Software Workflow Comparison, QSIR Semi-Quantification, and Environmental Risk Assessment

Code repository accompanying the manuscript (target: *Journal of Hazardous Materials*) comparing multiple non-target analysis (NTA) workflows applied to 11 monthly SPE-extracted landfill leachate samples analyzed by LC-HRMS (Thermo Orbitrap, positive and negative ionization, DDA).

## Repository structure

| Folder | Contents |
|---|---|
| [`01_workflow2_patRoon/`](01_workflow2_patRoon) | patRoon 3.0 (R) + SIRIUS 6 workflow — feature finding through annotation |
| [`02_workflow3_msdial_sirius/`](02_workflow3_msdial_sirius) | MS-DIAL 5 + SIRIUS 6.3.7 workflow — library prep, confidence-level integration |
| [`03_cfmid_library_building/`](03_cfmid_library_building) | CFM-ID predicted spectral library construction (NORMAN SusDat suspects + FAIR TPs) — shared input for both the MS-DIAL and Compound Discoverer workflows |
| [`04_qsir_semiquant/`](04_qsir_semiquant) | QSIR model (CatBoost) predicting ionization efficiency for semi-quantification without authentic standards |
| [`05_era/`](05_era) | Environmental risk assessment — post-hoc mass-accuracy grouping/deduplication of the RQ-annotated consensus table |
| [`06_chemometrics/`](06_chemometrics) | PCA + PLS-DA seasonal discrimination analysis |

**Not represented as code in this repo:**
- **Compound Discoverer (open-access library search)** and the **Compound Discoverer side of the CFM-ID workflow** (mzVault import/curation) were run entirely through the Thermo GUI — no scripts to include.
- **Consensus feature curation** (merging workflow outputs into one master table) was done without a standalone script; the result (`NTA_master_table_all_workflows.xlsx`) is included as a supplementary table with the manuscript rather than reproduced here.
- **RQ calculation** for the ERA (RQmax/RQmean from ECOSAR-derived PNEC values) was done in Excel per the methodology described in the manuscript's Materials & Methods — `05_era/` picks up after that point.
- An initial ML prioritization pipeline (PCA + Random Forest + Boruta) was explored but not used in the final manuscript; PCA + PLS-DA (`06_chemometrics/`) is the chemometric analysis actually reported.

Identification confidence levels follow **Schymanski et al. (2014)**: Level 2a (library spectral match), 2b (in silico annotation with MS2 support), 3 (tentative), 4/5 (low/no annotation).

---

## Script inventory

### `01_workflow2_patRoon/` — patRoon + SIRIUS
| Script | Purpose |
|---|---|
| `fix_mona_precursor.py` | Adds missing `Precursor_type`/`PrecursorMZ` to the curated MoNA MSP library (derived from `Ion_mode` + `ExactMass`) |
| `landfill_leachate.R` | Full patRoon 3.0 Sets workflow: XCMS feature finding → grouping/filtering → SIRIUS 6 formula generation (custom wrapper, `generateFormulasSIRIUS6()`) → MetFrag/PubChemLite + PubChem fallback → MoNA library search → merged `final` table |
| `nta_data_analysis.R` | Loads `final`, computes strict 5 ppm fragment-matching score, assigns Schymanski confidence levels, deduplicates, exports final CSVs |

Known open issue: `landfill_leachate.R` has an undefined-variable reference (`compounds_MF`, ~line 531) and a dead superseded code block after `#####To be deleted#######` — documented in the folder's README, not yet patched in the committed file.

### `02_workflow3_msdial_sirius/` — MS-DIAL + SIRIUS
| Script | Purpose |
|---|---|
| `mona_to_msdial.py` | Filters raw MoNA MSP for usable HRMS MS2 spectra, splits by polarity, derives precursor fields for MS-DIAL import |
| `fix_cfmid_msp_for_msdial.py` | Fixes tab separators and missing `Precursor_type` fields in CFM-ID-predicted MSPs so MS-DIAL will read them |
| `workflow3_confidence_levels_PI.py` / `_NI.py` | Integrates MS-DIAL alignment export + SIRIUS formula/structure/CANOPUS output into Schymanski-leveled results, per polarity |

### `03_cfmid_library_building/` — Shared CFM-ID predicted spectral libraries
| Script | Purpose |
|---|---|
| `precursor_extrraction.ipynb` | Extracts MS2 precursor masses from raw data, matches to NORMAN SusDat, builds CFM-ID input, parses CFM-ID output into the "leachate" MSP library used by both WF3 and Compound Discoverer |
| `merge_FAIR_TPs_data.ipynb` | Prepares the FAIR TPs (transformation products) compound list and builds the corresponding FAIR TPs MSP library |

Note: the actual CFM-ID prediction run (SMILES → predicted spectra) happens outside these notebooks (CLI or web tool) — not currently captured as a script.

### `04_qsir_semiquant/` — Predicted ionization efficiency
| Script | Purpose |
|---|---|
| `descriptors_only.ipynb` | Part 1: generates structural descriptors (PaDEL, Mordred, RDKit) for the calibration set. Part 2 (Cells A–D): applies the trained model to new NTA compounds and estimates sample concentrations |
| `IE_predicition_models.ipynb` | Trains/validates/exports the CatBoost QSIR model (leakage-safe preprocessing, algorithm comparison, K-sweep, y-randomization + equal-response baseline validation, PCA-leverage applicability domain) |

Reported performance: test RMSE = 0.253, MFE = 1.59×, R² = 0.675 (10-fold CV: RMSE = 0.323, MFE = 1.75×, R² = 0.603). Concentration formula: `sample concentration = area / predicted_slope / CF` (CF = 8).

Known open issues (see folder README for exact fixes): a stale hardcoded metric in a y-randomization print statement, a variable-ordering bug in `descriptors_only.ipynb`, and one superseded dead cell safe to delete.

### `05_era/` — Environmental risk assessment
| Script | Purpose |
|---|---|
| `ppm_grouping.ipynb` | Groups consensus features within 5 ppm mass accuracy (`neutral_mass`, `mz`) via Union-Find, then deduplicates each group down to the row with the highest `RQmax` (with a manually curated bypass list for cases requiring override) |

### `06_chemometrics/` — PCA + PLS-DA
| Script | Purpose |
|---|---|
| `pca_plsda_pipeline_v2.py` | CLI script: half-min imputation → log2 → row z-score → PCA (scree, score plots, loadings) → PLS-DA (Cold/Warm response, VIP scores). "v2" reflects a season reassignment (March → Warm, September → Cold) based on observed PCA score positions rather than a strict meteorological split |

---

## Repository conventions

- **Reproducibility:** original/raw source files (e.g. raw MoNA MSP, raw CFM-ID predictions) are never edited in place — corrected/derived versions are written as new files.
- **Two-script pattern (patRoon):** the expensive annotation run (`landfill_leachate.R`) is separated from the cheap-to-rerun scoring/filtering/export logic (`nta_data_analysis.R`), so thresholds can be iterated on without repeating a multi-hour SIRIUS/MetFrag run.
- **Figure style** (for any plots regenerated from these scripts): DejaVu Sans, 300 dpi, 1pt black 4-sided box axes; palette — dark green `#2D6A2D`, orange `#E07B2A`, purple `#7B3F9E`, gold `#C9A800`, sky blue `#3FA7D6`, burgundy `#4B1426`, steel blue `#4e79a7`.
- Figure-generation scripts are not included in this repository by default; available on request to reviewers.

## Environment

- R (patRoon 3.0, xcms, data.table), Python 3.13 (conda env `py313-env`)
- MS-DIAL 5, SIRIUS 6.3.7 (academic license), Compound Discoverer, MetFrag CLI, CFM-ID
- RDKit, Mordred, PaDEL, OpenBabel, CatBoost, XGBoost, scikit-learn

## Not included in this repo (by design)

Large third-party databases/tools and machine-specific configuration are intentionally excluded rather than committed — see each folder's README for exact provenance links (NORMAN SusDat, PubChemLite, MoNA, FAIR TPs, MetFrag CLI, `.Rprofile`/tool-path config).

## Citation / references

- Schymanski, E.L. et al. (2014) — confidence level framework for NTS identification.
- Hohrenk, L.L. et al. (2020) *Anal. Chem.* 92, 1898–1907; DOI: 10.1021/acs.analchem.9b04095.
