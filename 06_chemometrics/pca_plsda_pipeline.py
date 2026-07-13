"""
pca_plsda_pipeline.py
======================
Seasonal discrimination of LC-MS environmental water monitoring data.

Analysis:
  1. PCA  — unsupervised structure; score plot coloured AND shaped by
             meteorological season (Winter/Spring/Summer/Autumn)
  2. PLS-DA — supervised discrimination (Cold vs Warm period);
               score plot + VIP scores per feature

Input:  pca_input.xlsx  — rows = features, columns = months (11 samples)
Output: figures/  — all plots (PNG, 300 dpi)
        results/  — CSV tables

Usage:
    python pca_plsda_pipeline.py --input pca_input.xlsx --n_top 200
"""

import argparse
import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.preprocessing import LabelEncoder

warnings.filterwarnings("ignore")


# ─────────────────────────────────────────────────────────────
# 0.  CONFIG
# ─────────────────────────────────────────────────────────────
MONTH_ORDER = [
    "January", "February", "March", "April", "May", "June",
    "July", "August", "September", "October", "November", "December",
]

# Meteorological season per month
MET_SEASON_MAP = {
    "December": "Winter", "January": "Winter",  "February": "Winter",
    "March":    "Spring", "April":   "Spring",  "May":      "Spring",
    "June":     "Summer", "July":    "Summer",  "August":   "Summer",
    "September":"Autumn", "October": "Autumn",  "November": "Autumn",
}

# Binary period (for PLS-DA response)
PERIOD_MAP = {
    "December": "Cold", "January": "Cold", "February": "Cold",
    "March":    "Warm", "October": "Cold", "November": "Cold",
    "April":    "Warm", "May":     "Warm", "June":     "Warm",
    "July":     "Warm", "August":  "Warm", "September":"Cold",
}

# ── Visual encoding ──────────────────────────────────────────
# Color  = cold/warm period  (same in PCA and PLS-DA)
PERIOD_COLORS = {
    "Cold": "#234C6A",
    "Warm": "#4B1426",
}

# Shape  = meteorological season  (all months in same season → same marker)
SEASON_MARKERS = {
    "Winter": "s",   # square
    "Spring": "o",   # circle
    "Summer": "^",   # triangle up
    "Autumn": "D",   # diamond
}

SEASON_MARKER_SIZES = {
    "Winter": 110, "Spring": 110, "Summer": 120, "Autumn": 100,
}

FIG_DPI       = 300
SIZE_SCORE    = (8, 6)
SIZE_SCREE    = (7, 4)
SIZE_VIP      = (9, 7)


# ─────────────────────────────────────────────────────────────
# 1.  PREPROCESSING
# ─────────────────────────────────────────────────────────────
def impute_half_minimum(df: pd.DataFrame) -> pd.DataFrame:
    arr = df.values.copy().astype(float)
    for i in range(arr.shape[0]):
        row = arr[i, :]
        nz  = row[row > 0]
        row[row == 0] = nz.min() / 2.0 if len(nz) > 0 else 1e-10
        arr[i, :] = row
    return pd.DataFrame(arr, index=df.index, columns=df.columns)


def log2_transform(df: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(np.log2(df.values), index=df.index, columns=df.columns)


def row_zscore(df: pd.DataFrame) -> pd.DataFrame:
    arr   = df.values.copy().astype(float)
    mu    = arr.mean(axis=1, keepdims=True)
    sigma = arr.std(axis=1,  keepdims=True)
    sigma[sigma == 0] = 1
    return pd.DataFrame((arr - mu) / sigma, index=df.index, columns=df.columns)


# ─────────────────────────────────────────────────────────────
# 2.  PCA
# ─────────────────────────────────────────────────────────────
def run_pca(df_proc: pd.DataFrame):
    X   = df_proc.T.values
    pca = PCA(svd_solver="full")
    T   = pca.fit_transform(X)
    pc_labels = [f"PC{i+1}" for i in range(T.shape[1])]
    scores = pd.DataFrame(T, index=df_proc.columns, columns=pc_labels)
    return pca, scores


def plot_scree(pca: PCA, out_path: str) -> None:
    ev  = pca.explained_variance_ratio_ * 100
    n   = len(ev)
    idx = np.arange(1, n + 1)

    fig, ax1 = plt.subplots(figsize=SIZE_SCREE)
    ax2 = ax1.twinx()
    bars = ax1.bar(idx, ev, color="#4e79a7", alpha=0.85,
                   edgecolor="white", linewidth=0.7)
    line, = ax2.plot(idx, np.cumsum(ev), "o-", color="#e15759",
                     linewidth=1.8, markersize=5)
    ax1.set_xlabel("Principal Component", fontsize=11)
    ax1.set_ylabel("Variance Explained (%)", fontsize=11, color="#4e79a7")
    ax2.set_ylabel("Cumulative Variance (%)", fontsize=11, color="#e15759")
    ax1.tick_params(axis="y", colors="#4e79a7")
    ax2.tick_params(axis="y", colors="#e15759")
    ax1.set_xticks(idx)
    ax1.set_xticklabels([f"PC{i}" for i in idx], fontsize=9)
    ax2.set_ylim(0, 110)
    ax2.axhline(80, color="#e15759", linestyle="--", linewidth=0.8, alpha=0.5)
    for bar, val in zip(bars, ev):
        ax1.text(bar.get_x() + bar.get_width() / 2,
                 bar.get_height() + 0.5,
                 f"{val:.1f}%", ha="center", va="bottom", fontsize=7.5)
    ax1.legend([bars, line], ["Individual", "Cumulative"],
               loc="center right", fontsize=9)
    plt.title("Scree Plot — PCA of LC-MS Environmental Water Data",
              fontsize=12, pad=10)
    plt.tight_layout()
    plt.savefig(out_path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


def _draw_score_ax(ax, scores: pd.DataFrame,
                   dim_x: str, dim_y: str,
                   ev_x: float, ev_y: float,
                   months: list) -> None:
    """
    Shared scatter-plot helper for PCA and PLS-DA score plots.
    Color  = cold/warm period.
    Shape  = meteorological season (Winter/Spring/Summer/Autumn).
    """
    for month in months:
        if month not in scores.index:
            continue
        period  = PERIOD_MAP.get(month, "Warm")
        met_s   = MET_SEASON_MAP.get(month, "Spring")
        color   = PERIOD_COLORS[period]
        marker  = SEASON_MARKERS[met_s]
        sz      = SEASON_MARKER_SIZES[met_s]
        x_val   = scores.loc[month, dim_x]
        y_val   = scores.loc[month, dim_y]
        ax.scatter(x_val, y_val, color=color, marker=marker,
                   s=sz, zorder=3, edgecolors="white", linewidths=0.8)
        ax.annotate(month, (x_val, y_val),
                    textcoords="offset points", xytext=(6, 4),
                    fontsize=7.5, color=color, fontweight="bold")

    ax.set_xlabel(f"{dim_x}  ({ev_x:.1f}% variance)", fontsize=11)
    ax.set_ylabel(f"{dim_y}  ({ev_y:.1f}% variance)", fontsize=11)
    ax.axhline(0, color="grey", linewidth=0.6, linestyle="--")
    ax.axvline(0, color="grey", linewidth=0.6, linestyle="--")
    ax.grid(True, linestyle=":", linewidth=0.5, alpha=0.6)

    # Legend: period colours (filled squares) + season shapes (grey markers)
    period_handles = [
        mpatches.Patch(color=c, label=f"{p} period")
        for p, c in PERIOD_COLORS.items()
    ]
    season_handles = [
        Line2D([0], [0], marker=mk, color="#555555", linestyle="None",
               markersize=8, label=s)
        for s, mk in SEASON_MARKERS.items()
    ]
    ax.legend(
        handles=period_handles + [
            Line2D([0], [0], linestyle="none", label="")   # spacer
        ] + season_handles,
        fontsize=8, loc="best", framealpha=0.85, ncol=2,
    )


def plot_pca_scores(scores: pd.DataFrame, pca: PCA,
                    pc_x: str, pc_y: str, out_path: str) -> None:
    ev   = pca.explained_variance_ratio_ * 100
    ix   = int(pc_x[2:]) - 1
    iy   = int(pc_y[2:]) - 1
    months = [m for m in MONTH_ORDER if m in scores.index]

    fig, ax = plt.subplots(figsize=SIZE_SCORE)
    _draw_score_ax(ax, scores, pc_x, pc_y, ev[ix], ev[iy], months)
    ax.set_title(
        f"PCA Score Plot — {pc_x} vs {pc_y}\n"
        "Colour: cold/warm period  |  Shape: meteorological season",
        fontsize=11, pad=8,
    )
    plt.tight_layout()
    plt.savefig(out_path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


# ─────────────────────────────────────────────────────────────
# 3.  PLS-DA
# ─────────────────────────────────────────────────────────────
def run_plsda(df_proc: pd.DataFrame, n_components: int = 2):
    """Fit PLS-DA (binary response Cold=0 / Warm=1)."""
    X      = df_proc.T.values.astype(float)    # (n_months, n_features)
    months = list(df_proc.columns)
    labels = np.array([PERIOD_MAP.get(m, "Warm") for m in months])
    le     = LabelEncoder()
    y      = le.fit_transform(labels).astype(float)   # Cold=0, Warm=1

    pls = PLSRegression(n_components=n_components, scale=False)
    pls.fit(X, y)

    T = pls.x_scores_   # (n_months, n_comp)
    dim_labels = [f"LV{i+1}" for i in range(T.shape[1])]
    scores = pd.DataFrame(T, index=months, columns=dim_labels)
    return pls, scores, le


def vip_scores(pls: PLSRegression, X: np.ndarray) -> np.ndarray:
    """
    Variable Importance in Projection (VIP).
    VIP_j = sqrt( p * Σ_h [ W*_jh² · SS_h ] / SS_total )
    where W* = x_weights_, SS_h = Q_h² · ||T_h||²
    """
    T  = pls.x_scores_    # (n, n_comp)
    W  = pls.x_weights_   # (p, n_comp)
    Q  = pls.y_loadings_  # (1, n_comp)
    p  = W.shape[0]
    n_comp = T.shape[1]

    SS       = np.array([(Q[0, h] ** 2) * float(T[:, h] @ T[:, h])
                          for h in range(n_comp)])
    SS_total = SS.sum()
    vip      = np.sqrt(p * np.sum(W ** 2 * SS[np.newaxis, :], axis=1) / SS_total)
    return vip


def r2_per_component(pls: PLSRegression, X: np.ndarray, y: np.ndarray) -> list:
    """Approximate R²X per LV for axis label."""
    T   = pls.x_scores_
    var = []
    for h in range(T.shape[1]):
        ss = float(T[:, h] @ T[:, h]) / np.sum(X ** 2)
        var.append(ss * 100)
    return var


def plot_plsda_scores(scores: pd.DataFrame, pls: PLSRegression,
                      X: np.ndarray, out_path: str) -> None:
    months = [m for m in MONTH_ORDER if m in scores.index]
    rv     = r2_per_component(pls, X, None)

    fig, ax = plt.subplots(figsize=SIZE_SCORE)
    _draw_score_ax(ax, scores, "LV1", "LV2", rv[0], rv[1], months)
    ax.set_title(
        "PLS-DA Score Plot — LV1 vs LV2 (Cold vs Warm period)\n"
        "Colour: cold/warm period  |  Shape: meteorological season",
        fontsize=11, pad=8,
    )
    plt.tight_layout()
    plt.savefig(out_path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


def plot_vip(vip: np.ndarray, feature_ids: pd.Index,
             threshold: float, out_path: str) -> None:
    """Horizontal bar chart of features with VIP ≥ threshold, sorted by VIP."""
    vip_series = pd.Series(vip, index=feature_ids)
    high       = vip_series[vip_series >= threshold].sort_values()

    if len(high) == 0:
        print(f"  No features with VIP ≥ {threshold}; skipping VIP plot.")
        return

    # Cap display at top 60 for readability
    if len(high) > 60:
        high = high.nlargest(60)
        title_suffix = f" (top 60 of {len(vip_series[vip_series >= threshold])} shown)"
    else:
        title_suffix = ""

    fig_h = max(5, len(high) * 0.28)
    fig, ax = plt.subplots(figsize=(9, fig_h))

    colors = ["#e15759" if v >= 2.0 else "#f28e2b" if v >= 1.5 else "#4e79a7"
              for v in high.values]
    ax.barh(range(len(high)), high.values, color=colors,
            edgecolor="white", linewidth=0.5)
    ax.set_yticks(range(len(high)))
    ax.set_yticklabels(high.index, fontsize=7)
    ax.axvline(threshold, color="#333333", linewidth=1.2,
               linestyle="--", label=f"VIP = {threshold}")
    ax.axvline(2.0, color="#e15759", linewidth=1.0,
               linestyle=":", alpha=0.7, label="VIP = 2.0")
    ax.set_xlabel("VIP Score", fontsize=11)
    ax.set_title(
        f"PLS-DA Variable Importance in Projection (VIP ≥ {threshold}){title_suffix}\n"
        "Red: VIP ≥ 2.0  |  Orange: 1.5 ≤ VIP < 2.0",
        fontsize=11, pad=8,
    )
    ax.legend(fontsize=9)
    ax.grid(axis="x", linestyle=":", linewidth=0.5, alpha=0.6)
    plt.tight_layout()
    plt.savefig(out_path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path}")


# ─────────────────────────────────────────────────────────────
# 4.  MAIN
# ─────────────────────────────────────────────────────────────
def main(input_path: str, n_top: int = 200,
         out_figures: str = "figures_v2", out_results: str = "results_v2",
         vip_threshold: float = 1.5) -> None:

    os.makedirs(out_figures, exist_ok=True)
    os.makedirs(out_results, exist_ok=True)

    # ── Load ────────────────────────────────────────────────
    print("[1/7] Loading data …")
    df_raw = pd.read_excel(input_path, index_col=0)
    n_feat, n_samp = df_raw.shape
    n_zeros = int((df_raw == 0).sum().sum())
    pct_z   = n_zeros / df_raw.size * 100
    print(f"      {n_feat} features × {n_samp} samples")
    print(f"      Zeros: {n_zeros} ({pct_z:.1f}%)")

    # ── Preprocess ──────────────────────────────────────────
    print("[2/7] Preprocessing …")
    df_imp  = impute_half_minimum(df_raw)
    df_log  = log2_transform(df_imp)
    df_proc = row_zscore(df_log)
    df_proc.to_csv(os.path.join(out_results, "preprocessed_matrix.csv"))

    # ── PCA ────────────────────────────────────────────────
    print("[3/7] PCA …")
    pca, pca_scores = run_pca(df_proc)
    ev = pca.explained_variance_ratio_ * 100
    for i, v in enumerate(ev):
        print(f"        PC{i+1}: {v:.2f}%")
    pca_scores.to_csv(os.path.join(out_results, "pca_scores.csv"))

    # ── PCA figures ────────────────────────────────────────
    print("[4/7] PCA figures …")
    plot_scree(pca, os.path.join(out_figures, "01_scree_plot.png"))
    plot_pca_scores(pca_scores, pca, "PC1", "PC2",
                    os.path.join(out_figures, "02_pca_score_PC1vPC2.png"))
    plot_pca_scores(pca_scores, pca, "PC2", "PC3",
                    os.path.join(out_figures, "03_pca_score_PC2vPC3.png"))

    # ── PCA loadings ───────────────────────────────────────
    loadings = pd.DataFrame(
        pca.components_[:3, :].T, index=df_proc.index,
        columns=["PC1", "PC2", "PC3"],
    )
    loadings["abs_combined"] = np.sqrt((loadings[["PC1","PC2","PC3"]]**2).sum(axis=1))
    loadings = loadings.sort_values("abs_combined", ascending=False)
    loadings.to_csv(os.path.join(out_results, "pca_loadings_PC1_PC3.csv"))
    loadings.head(n_top).to_csv(
        os.path.join(out_results, f"pca_trend_informative_top{n_top}.csv"))

    # ── PLS-DA ─────────────────────────────────────────────
    print("[5/7] PLS-DA …")
    pls, plsda_scores, le = run_plsda(df_proc, n_components=2)
    X_plsda = df_proc.T.values.astype(float)
    vip = vip_scores(pls, X_plsda)
    n_vip15 = int((vip >= 1.5).sum())
    n_vip20 = int((vip >= 2.0).sum())
    print(f"      VIP > 1.5: {n_vip15} compounds")
    print(f"      VIP > 2.0: {n_vip20} compounds")

    # ── PLS-DA results ────────────────────────────────────
    plsda_scores.to_csv(os.path.join(out_results, "plsda_scores.csv"))
    vip_df = pd.DataFrame(
        {"VIP": vip}, index=df_proc.index
    ).sort_values("VIP", ascending=False)
    vip_df.to_csv(os.path.join(out_results, "plsda_vip_all.csv"))

    # For VIP > threshold: add mean_cold, mean_warm, influential_period
    vip_above = vip_df[vip_df["VIP"] >= vip_threshold].copy()
    cold_months = [m for m in df_raw.columns if PERIOD_MAP.get(m) == "Cold"]
    warm_months = [m for m in df_raw.columns if PERIOD_MAP.get(m) == "Warm"]
    vip_above["mean_cold"] = df_raw.loc[vip_above.index, cold_months].mean(axis=1).round(6)
    vip_above["mean_warm"] = df_raw.loc[vip_above.index, warm_months].mean(axis=1).round(6)
    vip_above["influential_period"] = np.where(
        vip_above["mean_cold"] > vip_above["mean_warm"], "Cold", "Warm"
    )
    vip_above.to_csv(os.path.join(out_results, f"plsda_vip_above{vip_threshold}.csv"))

    # ── PLS-DA figures ────────────────────────────────────
    print("[6/7] PLS-DA figures …")
    plot_plsda_scores(plsda_scores, pls, X_plsda,
                      os.path.join(out_figures, "04_plsda_score_LV1vLV2.png"))
    plot_vip(vip, df_proc.index, vip_threshold,
             os.path.join(out_figures, f"05_plsda_vip_above{vip_threshold}.png"))

    # ── Summary ───────────────────────────────────────────
    print("[7/7] Summary")
    print("=" * 55)
    print(f"  Features                  : {n_feat}")
    print(f"  Samples (months)          : {n_samp}")
    print(f"  Zeros imputed             : {n_zeros} ({pct_z:.1f}%)")
    print(f"  PCA PC1                   : {ev[0]:.2f}%")
    print(f"  PCA PC2                   : {ev[1]:.2f}%")
    print(f"  PCA PC3                   : {ev[2]:.2f}%")
    print(f"  PCA PC1–3 cumulative      : {sum(ev[:3]):.2f}%")
    print(f"  PCA trend-informative     : top {n_top}")
    print(f"  PLS-DA VIP > 1.5          : {n_vip15} compounds")
    print(f"  PLS-DA VIP > 2.0          : {n_vip20} compounds")
    print("=" * 55)
    print(f"Figures → {out_figures}/")
    print(f"Results → {out_results}/")
    print("Done.")


# ─────────────────────────────────────────────────────────────
# 5.  ENTRY POINT
# ─────────────────────────────────────────────────────────────
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="PCA + PLS-DA seasonal discrimination of LC-MS data"
    )
    parser.add_argument("--input",        default="pca_input.xlsx")
    parser.add_argument("--n_top",        type=int,   default=200)
    parser.add_argument("--vip_threshold",type=float, default=1.5)
    parser.add_argument("--figures_dir",  default="figures_v2")
    parser.add_argument("--results_dir",  default="results_v2")
    args = parser.parse_args()
    main(args.input, args.n_top, args.figures_dir,
         args.results_dir, args.vip_threshold)
