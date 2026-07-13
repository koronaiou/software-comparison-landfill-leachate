# Non-Target Screening of Landfill Leachate: Software Workflow Comparison, QSIR Semi-Quantification, Chemometrics, and Environmental Risk Assessment

Code repository accompanying the manuscript entitled From software choice to environmental risk assessment: non‑target LC‑HRMS workflow comparison, prioritization and ionization‑efficiency‑based semi‑quantification of landfill leachate contaminants by Lelouda-Athanasia Koronaiou, Vasileios Alampanos, Dimitri Abrahamsson, Dimitra A. Lambropoulou1. The manuscript is focused comparing four non-target analysis (NTA) workflows applied to 11 monthly SPE-extracted landfill leachate samples analyzed by LC-HRMS (Thermo Orbitrap, positive and negative ionization, DDA).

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
| **Environmental risk assessment (ERA)** | Environmental risk assessment — post-hoc mass-accuracy grouping/deduplication of the RQ-annotated consensus table | [`05_era/`](05_era) |
| **Chemometric analysis** | PCA + PLS-DA seasonal discrimination analysis | [`06_chemometrics/`](06_chemometrics) |


---

## Script inventory





## Environment

- R (patRoon 3.0, xcms, data.table), Python 3.13 (conda env py313-env)
- MS-DIAL 5, SIRIUS 6.3.7 (academic license), Compound Discoverer, MetFrag CLI, CFM-ID
- RDKit, Mordred, PaDEL, OpenBabel, CatBoost, XGBoost, scikit-learn

## Citation / references

- Schymanski, E.L. et al. (2014) — confidence level framework for NTS identification.


