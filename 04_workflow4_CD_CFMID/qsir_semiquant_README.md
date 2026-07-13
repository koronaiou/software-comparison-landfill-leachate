# QSIR Semi-Quantification — Predicted Ionization Efficiency (IE)

CatBoost QSIR model that predicts ionization efficiency (as log₁₀ calibration slope) from molecular structure, used to estimate concentrations for compounds with no authentic calibration standard.

## Pipeline order

```
1. descriptors_only.ipynb   (Sections 1-5)   → generate structural descriptors for the calibration compound set
2. IE_predicition_models.ipynb                → train/validate/save the CatBoost QSIR model
3. descriptors_only.ipynb   (Cells A, B, C, D) → apply the saved model to new NTA compounds, estimate concentrations
```

`descriptors_only.ipynb` is really two notebooks in one — despite the name, the back half (Cells A–D) isn't descriptor generation, it's model *application* (predict IE → estimate concentration). Worth splitting into `01_generate_descriptors.ipynb` and `03_apply_model_and_estimate_conc.ipynb` when you next touch it, so the filename matches what's actually inside.

---

## `descriptors_only.ipynb` — Part 1: Descriptor generation (Sections 1–5)

Computes every structural descriptor/fingerprint block for each compound in `Master_Compound_Library.xlsx` ("All Compounds" sheet), keyed by `Original Name`.

| Section | Descriptor block | Tool | Notes |
|---|---|---|---|
| 1 | Setup | RDKit | Desalts (largest fragment) + canonicalizes SMILES; bad SMILES kept as-is for PaDEL, become NaN for RDKit-based blocks |
| 2 | CDK Substructure, PubChem CACTVS, Klekota–Roth, MACCS keys, PaDEL 1D/2D | PaDEL (`padelpy`) | Requires Java on PATH; Klekota–Roth (4860 bits) is the slow step; compounds >60 heavy atoms (`HEAVY_MAX`) skip the 2D block; `IPMolecularLearning` disabled (XML parser incompatible with JDK ≥9) |
| 3 | FP3 path fingerprint (55 bits) | OpenBabel | Optional — script detects if FP3 pattern data is unavailable on the build and skips gracefully rather than failing |
| 4 | 2D descriptors | Mordred (`mordredcommunity`) | Errors → NaN; unparsable structures → all-NaN row |
| 5 | ECFP2 / ECFP4 (2048 bits each) | RDKit Morgan fingerprint generator | radius 1 and 2 respectively |
| (extra) | Extended CDK fingerprint (1024 bits) | PaDEL | Separate single-fingerprint batch run |
| (extra) | 3D descriptors | Mordred (full 2D+3D) | Embeds a 3D conformer per compound (RDKit `EmbedMolecule`, MMFF/UFF-optimized), same 60-heavy-atom cutoff, 3 retry seeds before giving up |
| Merge | Combines all saved block CSVs into one wide matrix | — | Inner-concatenates on `Original Name`; drops duplicate columns; output `all_descriptors.csv` |

**Output:** one CSV per descriptor block in `descriptors_out/`, plus merged `all_descriptors.csv`.

**Dependencies:**
```bash
pip install rdkit padelpy mordredcommunity openbabel-wheel pandas numpy
```
Also requires: **Java** on PATH (for PaDEL — `java -version` must work), and OpenBabel's `patterns.txt` data file locatable via `BABEL_DATADIR` (the notebook auto-detects common install locations; FP3 is skipped, not fatal, if not found).

---

## `IE_predicition_models.ipynb` — Model training, validation, and export

Trains the QSIR model on ESI+ (PI) compounds only; ESI− (NI) compounds are held out entirely as an external out-of-distribution stress test.

### Steps

1. **Build calibration targets** — for each compound in the `levels` sheet of `Master_Compound_Library.xlsx`, fits a linear calibration curve (peak area vs. concentration level) and computes slope + r². Drops compounds with r² < `R2_MIN` (0.98) as too noisy to trust as a modeling target.
2. **Join descriptors** — inner join of `log10(slope)` (the modeling target, `logIE`) with the merged descriptor matrix from `descriptors_only.ipynb`, on compound name.
3. **Split by ionization mode** — `Ionization` column in the "All Compounds" sheet splits PI (training pool) from NI (external check, never trained on).
4. **Train/test split** — 80/20 (`TEST_SIZE = 0.20`), `random_state = 42`.
5. **Leakage-safe preprocessing** — fit exclusively on the training fold, then applied identically to test and NI sets via a shared `preprocess()` closure:
   - Missing-value filter (drop descriptors with >10 missing values in training)
   - Classify continuous vs. binary per descriptor
   - Impute (median for continuous, 0 for binary)
   - Near-zero-variance filter (variance > 1e-8 for continuous; minority-class frequency ≥ 20% for binary)
   - Pairwise correlation filter (drop the more-correlated-with-everything-else member of any pair with |r| > 0.75)
   - Standardize continuous columns (train mean/std only)
6. **Algorithm comparison** — 10-fold CV (`cross_val_predict`) across MLR, Ridge, RF, RF-with-feature-selection, CatBoost, XGBoost on the full preprocessed feature set (938 descriptors). CatBoost wins (lowest RMSE) → selected for the K-sweep.
7. **Feature count (K) sweep** — `SelectKBest(f_regression)` at K ∈ {50…all}, CatBoost re-evaluated by 10-fold CV at each K; selects the smallest K within 0.005 RMSE of the minimum (parsimony preference).
8. **Final model fit** — CatBoost (`iterations=600, learning_rate=0.05, depth=6`) trained on the full preprocessed training set, evaluated once on the held-out PI test set. **Reported result: test RMSE = 0.253, MFE = 1.59×, R² = 0.675** (10-fold CV during development: RMSE = 0.323, MFE = 1.75×, R² = 0.603).
9. **Validation — equal-response baseline:** predicts the training-set mean `logIE` for every test compound (the "no model" floor).
10. **Validation — y-randomization:** shuffles training targets and retrains 5×; real model must clearly outperform. Also produces `y_randomization.png`.
11. **NI external stress test** — the PI-trained model is applied to all 40 held-out NI compounds. Applicability domain (AD) via PCA leverage (Williams-plot approach): PCA fit on training descriptor space (95% variance retained), leverage `h = z(ZᵀZ)⁻¹zᵀ`, threshold `h* = 3p/n`. NI compounds with `h > h*` are flagged out-of-domain.
12. **PFAS / structural-outlier breakdown** — NI results further split by a hardcoded PFAS name list (`PFAS_NAMES`) and two manually identified structural outliers (`Fludioxonil_M-H`, `Fipronil_M-H`), to separate genuine model failure from known out-of-domain chemistries.
13. **Feature importances** — CatBoost built-in importance, top 20 plotted (`feature_importances.png`). Top descriptors are charge-weighted autocorrelations (PNSA5, MDEO-11, per project notes).
14. **Parity plot** (publication figure) — training points shown via honest out-of-fold CV predictions, test points from the single held-out evaluation. Saved as `parity_plot.png`.
15. **Save model payload** — `joblib.dump()` of a single dict containing the fitted model, every preprocessing mask/parameter (`m_miss`, `nzv`, `m_corr`, `fill`, `cont`, `mu`, `sd`), the AD components (`pca`, `M`, `hstar`), and reported metrics. Saved to `ie_model_catboost.joblib` — this is the file `descriptors_only.ipynb`'s Cells A–D load to apply the model to new compounds.
16. **`predict_new()`** — the reusable prediction function (also duplicated inside `descriptors_only.ipynb` Cell B for standalone use): applies the saved preprocessing pipeline to new descriptor rows, predicts `logIE`, converts to `predicted_slope = 10^logIE`, computes AD leverage, flags `in_domain`.

**Dependencies:**
```bash
pip install pandas numpy scikit-learn catboost xgboost matplotlib joblib
```

---

## `descriptors_only.ipynb` — Part 2: Model application (Cells A–D)

Applies the saved `ie_model_catboost.joblib` to new (non-calibration) NTA compounds and converts predictions into reported sample concentrations.

| Cell | What it does |
|---|---|
| A | Computes the same descriptor set for new NTA compounds (`nta_compounds.xlsx`, requires `smiles`/`inchikey`/`id` columns) — mirrors Part 1's generation logic |
| B | *(superseded — see Known Issues; safe to delete)* |
| C | Loads monthly peak areas (`nta_compounds_areas.xlsx`), joins to predictions, computes **extract concentration = peak area / predicted_slope** per compound per month |
| D | Converts extract concentration → **sample concentration**, dividing by the SPE concentration factor `CF = V_sample / V_extract = 4.0 mL / 0.5 mL = 8×`. Exports `nta_predictions.xlsx` with three sheets: `Sample_conc_ugL` (final, reportable), `Extract_conc_ugL` (intermediate), `Areas_raw` (traceability) |

This is the origin of the documented formula: **`sample concentration = area / predicted_slope / CF (CF=8)`**.

---

## Known issues

- **`IE_predicition_models.ipynb`, Cell 10:** the y-randomization comparison print statement hardcodes stale literal values (`"Real model: RMSE=0.333 R²=0.555"`) that don't match the actual test-set result from Cell 9 (RMSE=0.253, R²=0.675) — and the same stale `0.333` literal is reused in the "x better" ratio calculation, making that number wrong too. **Fix:** compute `real_rmse`/`real_r2` from `yte`/`pte` immediately before the print block (both already in scope from Cell 9) and reference the variables instead of hardcoded numbers:
  ```python
  real_rmse = float(np.sqrt(np.mean((yte - pte) ** 2)))
  real_r2   = r2_score(yte, pte)

  print(f"\n  Mean shuffled:  RMSE={np.mean(yr_rmse):.3f}  R²={np.mean(yr_r2):.3f}")
  print(f"  Real model:     RMSE={real_rmse:.3f}                R²={real_r2:.3f}")
  print(f"  Ratio (real/shuffled RMSE): {real_rmse/np.mean(yr_rmse):.2f}x better")
  ```
  (Cell 11 recomputes the same two values locally for its plot — harmless duplication, but could be simplified to reuse Cell 10's variables once this fix is in.)

- **`descriptors_only.ipynb`, Cell 16:** `MODEL_OUT` is referenced (`joblib.load(MODEL_OUT)`) three lines before it's actually assigned later in the same cell. Move the `MODEL_OUT = "ie_model_catboost.joblib"` assignment above its first use.

- **`descriptors_only.ipynb`, Cell 17 — delete entirely.** This cell is fully working code, not broken — but it's dead weight, superseded by Cell 18 (`Cell C (fixed)`). It assumes `nta_compounds.xlsx` has a single `"area"` column, but the actual data has monthly areas in a separate file (`nta_compounds_areas.xlsx`), so its `if "area" in nta.columns` check is always `False` in practice: it falls into the `else` branch, writes an all-NaN `concentration` column to `nta_predictions.xlsx`, and re-runs `predict_new()` a second time for no benefit. Cell 18 then immediately overwrites that same output file with the correct monthly-area-based calculation, so the final result isn't corrupted — but Cell 17 is confusing to anyone reading the notebook (it looks like the real concentration path but isn't) and safe to remove outright, since nothing downstream depends on anything it defines.

- **`descriptors_only.ipynb`, Cell 13:** ends with a dead line, `base_path = os.path.join(...) if os.path.exists(...) else os`, which assigns the `os` module itself in the fallback branch. `base_path` is never referenced afterward — safe to delete.

- PFAS compounds and two specific structural outliers are excluded from NI validation via hardcoded name lists (`PFAS_NAMES`, `STRUCTURAL_OUTLIERS`) — fine for a one-off analysis, but if the compound library changes, these lists need manual updating; they won't auto-detect new PFAS entries.

## Not included in this repo
`Master_Compound_Library.xlsx`, `nta_compounds.xlsx`, `nta_compounds_areas.xlsx` — project-specific data files, not third-party, but also not code; keep as your own local/private data rather than committing (or commit if you're fine with them being public — your call, unlike the WF2/WF4 external databases these are entirely your own data).
