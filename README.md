# Non-Target Screening of Landfill Leachate: Software Workflow Comparison, QSIR Semi-Quantification, Chemometrics, and Environmental Risk Assessment

Code repository accompanying the manuscript entitled From software choice to environmental risk assessment: non‑target LC‑HRMS workflow comparison, prioritization and ionization‑efficiency‑based semi‑quantification of landfill leachate contaminants. The manuscript is focused comparing four non-target analysis (NTA) workflows applied to 11 monthly SPE-extracted landfill leachate samples analyzed by LC-HRMS (Thermo Orbitrap, positive and negative ionization, DDA).

<img width="1328" height="531" alt="graphical abstract" src="https://github.com/user-attachments/assets/388046c8-7629-46b1-b6e6-d79fc7490b28" />


## Project overview

Four independent NTA workflows were run on the same raw data and compared, then merged into a consensus feature table used for semi-quantification, ML-based prioritization, and environmental risk assessment:

| Workflow | Description | Folder |
|---|---|---|
| **WF2** | patRoon 3.0 (R), Sets workflow — SIRIUS 6 + MetFrag (PubChemLite) + MoNA | [`01_workflow2_patRoon/`](01_workflow2_patRoon) |
| **WF3** | MS-DIAL 5 + SIRIUS 6.3.7 workflow — library prep, confidence-level integration | [`02_workflow3_msdial_sirius/`](02_workflow3_msdial_sirius) |
| **WF3 and WF4** | CFM-ID predicted spectral library construction (NORMAN SusDat suspects + FAIR TPs) — shared input for both the MS-DIAL and Compound Discoverer workflows | [`03_cfmid_library_building/`](03_cfmid_library_building) |

Downstream sub-studies:

| Sub-study | Description | Folder |
|---|---|---|
| **QSIR semi-quantification** | QSIR model (CatBoost) predicting ionization efficiency for semi-quantification without authentic standards | [`04_qsir_semiquant/`](04_qsir_semiquant) |
| **Environmental risk assessment (ERA)** | Environmental risk assessment based deduplication — post-hoc mass-accuracy grouping/deduplication of the RQ-annotated consensus table | [`05_era/`](05_era) |
| **Chemometric analysis** | PCA + PLS-DA seasonal discrimination analysis | [`06_chemometrics/`](06_chemometrics) |


---

---

## Script inventory

#### `01_workflow2_patRoon/` — patRoon + SIRIUS
| Script | Purpose |
|---|---|
| `fix_mona_precursor.py` | Adds missing `Precursor_type`/`PrecursorMZ` to the curated MoNA MSP library (derived from `Ion_mode` + `ExactMass`) |
| `landfill_leachate.R` | Full patRoon 3.0 Sets workflow: XCMS feature finding → grouping/filtering → SIRIUS 6 formula generation (custom wrapper, `generateFormulasSIRIUS6()`) → MetFrag/PubChemLite + PubChem fallback → MoNA library search → merged `final` table |
| `nta_data_analysis.R` | Loads `final`, computes strict 5 ppm fragment-matching score, assigns Schymanski confidence levels,  exports final CSVs |


#### `02_workflow3_msdial_sirius/` — MS-DIAL + SIRIUS
| Script | Purpose |
|---|---|
| `mona_to_msdial.py` | Filters raw MoNA MSP for usable HRMS MS2 spectra, splits by polarity, derives precursor fields for MS-DIAL import |
| `fix_cfmid_msp_for_msdial.py` | Fixes tab separators and missing `Precursor_type` fields in CFM-ID-predicted MSPs so MS-DIAL will read them |
| `workflow3_confidence_levels_PI.py` / `_NI.py` | Integrates MS-DIAL alignment export + SIRIUS formula/structure/CANOPUS output into Schymanski-leveled results, per polarity |

#### `03_cfmid_library_building/` — Shared CFM-ID predicted spectral libraries
| Script | Purpose |
|---|---|
| `precursor_extrraction.ipynb` | Extracts MS2 precursor masses from raw data, matches to NORMAN SusDat, builds CFM-ID input, parses CFM-ID output into the "leachate" MSP library used by both WF3 and Compound Discoverer |
| `merge_FAIR_TPs_data.ipynb` | Prepares the FAIR TPs (transformation products) compound list and builds the corresponding FAIR TPs MSP library |

Note: the actual CFM-ID prediction run (SMILES → predicted spectra) happens outside these notebooks (CLI or web tool).

#### `04_qsir_semiquant/` — Predicted ionization efficiency
| Script | Purpose |
|---|---|
| `descriptors_only.ipynb` | Part 1: generates structural descriptors (PaDEL, Mordred, RDKit) for the calibration set. Part 2 (Cells A–D): applies the trained model to new NTA compounds and estimates sample concentrations |
| `IE_predicition_models.ipynb` | Trains/validates/exports the CatBoost QSIR model (leakage-safe preprocessing, algorithm comparison, K-sweep, y-randomization + equal-response baseline validation, PCA-leverage applicability domain) |

Reported performance: test RMSE = 0.253, MFE = 1.59×, R² = 0.675 (10-fold CV: RMSE = 0.323, MFE = 1.75×, R² = 0.603). Concentration formula: `sample concentration = area / predicted_slope / CF` (CF = 8).

#### `05_era/` — Environmental risk assessment
| Script | Purpose |
|---|---|
| `ppm_grouping.ipynb` | Groups consensus features within 5 ppm mass accuracy (`neutral_mass`, `mz`) via Union-Find, then deduplicates each group down to the row with the highest `RQmax` |

#### `06_chemometrics/` — PCA + PLS-DA
| Script | Purpose |
|---|---|
| `pca_plsda_pipeline_v2.py` | CLI script: half-min imputation → log2 → row z-score → PCA (scree, score plots, loadings) → PLS-DA (Cold/Warm response, VIP scores) |

---



## Environment

- R (patRoon 3.0, xcms, data.table), Python 3.13 (conda env py313-env)
- MS-DIAL 5, SIRIUS 6.3.7 (academic license), Compound Discoverer, MetFrag CLI, CFM-ID
- RDKit, Mordred, PaDEL, OpenBabel, CatBoost, XGBoost, scikit-learn

## Citation / references

- Schymanski, E.L. et al. (2014) — confidence level framework for NTS identification.


