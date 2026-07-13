# Non-Target Screening of Landfill Leachate: Software Workflow Comparison, QSIR Semi-Quantification, ML Prioritization, and Environmental Risk Assessment

Code repository accompanying the manuscript entitled From software choice to environmental risk assessment: non‑target LC‑HRMS workflow comparison, prioritization and ionization‑efficiency‑based semi‑quantification of landfill leachate contaminants by Lelouda-Athanasia Koronaiou, Vasileios Alampanos, Dimitri Abrahamsson, Dimitra A. Lambropoulou1. The manuscript is focused comparing four non-target analysis (NTA) workflows applied to 11 monthly SPE-extracted landfill leachate samples analyzed by LC-HRMS (Thermo Orbitrap, positive and negative ionization, DDA).

## Project overview

Four independent NTA workflows were run on the same raw data and compared, then merged into a consensus feature table used for semi-quantification, ML-based prioritization, and environmental risk assessment:

| Workflow | Description | Folder |
|---|---|---|
| **WF1** | Compound Discoverer |   |
| **WF2** | patRoon 3.0 (R), Sets workflow — SIRIUS 6 + MetFrag (PubChemLite) + MoNA | [`01_workflow2_patRoon/`](01_workflow2_patRoon) |
| **WF3** | MS-DIAL 5 + SIRIUS 6.3.7 (full pipeline: formulas, ZODIAC, fingerprints, CANOPUS, structures) | [`02_workflow3_msdial_sirius/`](02_workflow3_msdial_sirius) |
| **WF4** | Compound Discoverer + CFM-ID-predicted spectral libraries | [`03_workflow4_CD_CFMID/`](03_workflow4_CD_CFMID) |

Downstream sub-studies:

| Sub-study | Description | Folder |
|---|---|---|
| **QSIR semi-quantification** | Predicted ionization efficiency (IE) model (CatBoost) for concentration estimation without standards | [`04_qsir_semiquant/`](04_qsir_semiquant) |
| **Environmental risk assessment (ERA)** | Risk quotient (RQ) calculation and figures | [`05_era_risk_assessment/`](05_era_risk_assessment) |
| **Chemometric analysis** | PCA + PLS-DA | [`06_ml_prioritization/`](06_chemometrics) |
| **Figures** | Shared plotting scripts (Hohrenk-style intersection figure, heatmaps, etc.) | [`07_figures/`](07_figures) |


---

## Script inventory


### 02 — Workflow 2: patRoon (R)
| Script | Purpose | Status |
|---|---|---|
| `NTA_workflow.R` | Script 1: full patRoon Sets workflow — feature grouping, SIRIUS 6 formula generation (custom wrapper), MetFrag (PubChemLite + PubChem fallback), MoNA library search, merge into `final` table with quality flags | ✅ |
| `NTA_data_analysis.R` | Script 2: loads `final` table, calculates `fragScore_norm_5ppm`, assigns ID confidence levels (2a/2b/3/4/5), deduplicates by InChIKey14 + SMILES + formula + RT bin (1 min), exports high-confidence unique compound list | ✅ |
| `fix_mona_precursor.py` | Standalone fix for curated MoNA MSP file — adds `Precursor_type`/`PrecursorMZ` fields derived from `Ion_mode`/`ExactMass`; writes `MoNA_curated_with_precursor.msp` (original MSP never modified) | ✅ |

**Known bugs/fixes documented in code comments:**
- `fragScore_norm_5ppm` must call `annotatedPeakList(..., index = 1)` (top-scoring candidate), not `index = i` (group position) — the latter silently zeroes out most scores.
- `consensus()` fails on Sets-workflow `fGroups` from different objects; replaced with manual `rbind`.


### 04 — Workflow 4: Compound Discoverer + CFM-ID
| Script | Purpose | Status |
|---|---|---|
| *(CFM-ID prediction / library-building script)* | Generates predicted spectral libraries for CD import | 📝 |
| *(CD + CFM-ID filter set export)* | Produces `workflow4_Leachate_PI_04_filter_set.xlsx` / `_NI_04_filter_set.xlsx` | 📝 |


### 06 — QSIR semi-quantification
| Script | Purpose | Status |
|---|---|---|
| *(descriptor generation)* | PaDEL (2D + fingerprints), Mordred (2D + 3D), RDKit Morgan fingerprints | 📝 |
| *(model training/selection)* | Leakage-safe preprocessing (train-only fit), model comparison, CatBoost selected as final (CV RMSE 0.323, MFE 1.75×, R² 0.603; test RMSE 0.253, MFE 1.59×, R² 0.675); y-randomization + equal-response baseline validation | 📝 |

### 07 — ML prioritization
| Script | Purpose | Status |
|---|---|---|
| `nta_prioritization.py` | PCA + Random Forest + Boruta on 600 features × 11 samples; three-period seasonal target (cold/mid/fall) vs. binary split (LOO-CV accuracy 0.82, macro-OVR AUC 0.96) | 📝 |
| `pca_plsda_pipeline.py` | PCA + PLS-DA + VIP score pipeline (half-min imputation, log2 transform, row z-score); v2 reassigns March/September cold-warm labels | 📝 |
| `heatmap_plsda.py` | Dual-chamber hierarchical clustermap of VIP-selected compounds (ID-level symbols, workflow-origin sidebar) | 📝 |

### 08 — Environmental risk assessment (ERA)
| Script | Purpose | Status |
|---|---|---|
| *(ERA figures script)* | Monthly ΣRQ bars, prioritization scatter, top-30 heatmap, stacked detection-count bars + workflow-comparison variants | 📝 |

### 09 — Figures (shared)
| Script | Purpose | Status |
|---|---|---|
| | 3-panel: (A) total features/workflow, (B) absolute exclusive/intersection counts, (C) circle-grid of intersection % per workflow | 📝 |


---

## Repository conventions

- **Reproducibility:** original/raw source files (e.g., raw MoNA MSP) are never edited in place — corrected versions are written as new files with a suffix (e.g., `_with_precursor`, `_v2`).
- **Figure style:** DejaVu Sans, 300 dpi, 1pt black 4-sided box axes; palette — dark green `#2D6A2D`, orange `#E07B2A`, purple `#7B3F9E`, gold `#C9A800`, sky blue `#3FA7D6`, burgundy `#4B1426`, steel blue `#4e79a7`.
- **Numbers verification:** manuscript statistics are computed directly from data files before being written into text, not copied from memory.

## Environment

- R (patRoon 3.0, XCMS), Python 3.13 (conda env `py313-env`)
- MS-DIAL 5, SIRIUS 6.3.7 (academic license), Compound Discoverer, MetFrag, CFM-ID, OPSIN (py2opsin, Java 21)
- RDKit, Mordred, PaDEL, CatBoost, XGBoost, scikit-learn, Boruta

## Citation / references

- Schymanski, E.L. et al. (2014) — confidence level framework for NTS identification.

---

