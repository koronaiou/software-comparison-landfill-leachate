# Chemometrics — PCA + PLS-DA Seasonal Discrimination

Unsupervised (PCA) and supervised (PLS-DA) chemometric analysis of the consensus feature table across the 11 monthly samples, used to identify which compounds drive seasonal/cold-warm separation in the dataset.

## `pca_plsda_pipeline_v2.py`

Single command-line script, no notebook. This is the **v2** version — season assignments were revised from a straight meteorological cold/warm split based on where samples actually fell in PCA score space: March was moved from Cold to Warm and September from Warm to Cold (see `PERIOD_MAP`), which changed the VIP-selected compound count from 44 (v1) to 59 (v2).

### Usage
```bash
python pca_plsda_pipeline_v2.py --input pca_input.xlsx --n_top 200 --vip_threshold 1.5
```

| Argument | Default | Meaning |
|---|---|---|
| `--input` | `pca_input.xlsx` | Rows = features, columns = 11 monthly samples |
| `--n_top` | `200` | Number of top PCA-loading features to export as "trend-informative" |
| `--vip_threshold` | `1.5` | PLS-DA VIP cutoff for the "discriminating compounds" export and plot |
| `--figures_dir` | `figures_v2` | Output folder for PNGs |
| `--results_dir` | `results_v2` | Output folder for CSVs |

### Pipeline

1. **Load** — `pca_input.xlsx`, reports feature/sample counts and zero-value percentage.
2. **Preprocess** (in order, each step feeding the next):
   - **Half-minimum imputation** — zeros in each feature row replaced with half the row's smallest non-zero value (or `1e-10` if the row is all zero)
   - **Log2 transform**
   - **Row-wise z-score** — mean-centers and scales each feature across the 11 samples (std=1; rows with zero variance get std forced to 1 to avoid divide-by-zero)
   - Saves `preprocessed_matrix.csv`
3. **PCA** — full SVD (`sklearn.decomposition.PCA(svd_solver="full")`) on the transposed matrix (samples × features). Outputs:
   - `pca_scores.csv`
   - Scree plot (`01_scree_plot.png`) — bars = individual variance, line = cumulative, 80% reference line
   - Score plots PC1 vs PC2 and PC2 vs PC3 (`02_...png`, `03_...png`)
   - Loadings for PC1–PC3, ranked by combined magnitude (`sqrt(PC1²+PC2²+PC3²)`) → `pca_loadings_PC1_PC3.csv` and the top-N subset `pca_trend_informative_top{n_top}.csv`
4. **PLS-DA** — binary response (Cold=0/Warm=1 via `LabelEncoder`, per `PERIOD_MAP`), 2 latent variables, `scale=False` (data already z-scored in step 2). Outputs:
   - `plsda_scores.csv`
   - VIP scores for every feature, full table (`plsda_vip_all.csv`) and the above-threshold subset with `mean_cold`, `mean_warm`, and `influential_period` (whichever mean is higher) added (`plsda_vip_above{threshold}.csv`)
   - Score plot LV1 vs LV2 (`04_plsda_score_LV1vLV2.png`)
   - VIP bar chart for features above threshold, capped at top 60 for readability, color-coded (red ≥2.0, orange 1.5–2.0, blue below) (`05_plsda_vip_above{threshold}.png`)
5. **Summary** — prints feature/sample counts, zeros imputed, PC1–3 variance and cumulative, VIP counts at 1.5 and 2.0.

### Visual encoding (shared between PCA and PLS-DA score plots)
- **Color** = cold/warm period — `#234C6A` (Cold), `#4B1426` (Warm)
- **Shape** = meteorological season — square (Winter), circle (Spring), triangle (Summer), diamond (Autumn)
- Each point is annotated with its month name.

### VIP calculation
Implemented manually (not via a library) following the standard formula:
```
VIP_j = sqrt( p * Σ_h[ W*_jh² · SS_h ] / SS_total )
```
where `W*` = PLS x-weights, `SS_h = Q_h² · ||T_h||²` per latent variable, `SS_total` = sum over all LVs, `p` = number of features. `r2_per_component()` (used only for score-plot axis labels) approximates %variance captured per LV; note its `y` parameter is accepted but unused — harmless, just an unused-argument code smell, not a bug.

### Dependencies
```bash
pip install numpy pandas matplotlib scikit-learn openpyxl
```
(`openpyxl` needed by `pd.read_excel` for `.xlsx` input.)

---

## Missing from this folder

Per project notes, a companion script **`heatmap_plsda.py`** builds a dual-chamber hierarchical clustermap of the VIP-selected compounds from this pipeline's output (`sns.clustermap`, Ward/Euclidean clustering, VIP + NTA-workflow-origin sidebars, ID-level star/circle symbols for Level 2a/2b, twin vertical colorbars) — not yet uploaded. Add it here alongside this script once available; it's the natural Step 2 of this chemometrics folder (PCA/PLS-DA → heatmap of the VIP-selected hits).
