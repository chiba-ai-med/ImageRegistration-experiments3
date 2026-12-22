"""Reviewer-response figures (brain / 251208).

R1  method comparison: mean CC + spatial-bootstrap 95% CI + all 40 per-pair
    values (dots) per method, including the metadata-only baseline and the
    guided-PLS variants.
R2  per-pair paired scatter: guided-PLS vs metadata-only baseline.
R3  forest plot of paired differences in mean CC (guidedpls - other),
    95% block-bootstrap CI at three block-grid sizes.
R4  category imbalance / granularity: class sizes, contribution to M,
    singular-value spectra of M for the three variants.

All statistics are read from reviewer_response/tables/ (no recomputation).
Colors follow the existing Fig 3B palette (src/render_cc_barplot.py); every
bar/point is identified by a direct text label, so identity never relies on
color alone. Usage: python3 reviewer_response/scripts/05_figures.py [dataset]
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "reviewer_response" / "tables"
FIG = ROOT / "reviewer_response" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
MAIN_GRID = "10x10"

best = dict(line.split("\t") for line in
            (TAB / f"{DATASET}_best_ot_params.txt")
            .read_text().strip().split("\n"))

TITLE = {"251208": ("Brain (SL12→ST32)", "all 40 marker pairs"),
         "kidney": ("Kidney (Neg-mode MSI→ST)",
                    "the single marker pair FA 22:6 × Slc27a2")}[DATASET]

COLORS = {
    "guidedpls": "#E41A1C",
    "guidedpls_coarse": "#A65628",
    "guidedpls_classbalanced": "#F781BF",
    "metadata_baseline": "#4D4D4D",
    "aggpca": "#984EA3",
    "aggpca_ls": "#FFB000",
    "aggpca_official": "#6A3D9A",
    "aggpca_official_ls": "#B8860B",
    "qgw": "#1B9E77", "frlc": "#D95F02", "lrgw": "#7570B3",
    "ir_sum_rigid": "#E7298A", "ir_sum_affine": "#66A61E",
    "ir_sum_sitk_rigid": "#E6AB02", "ir_anat_rigid": "#A6761D",
    "ir_anat_affine": "#666666", "ir_anat_sitk_rigid": "#1F78B4",
}
DISPLAY = {
    "guidedpls": "guided-PLS (original)",
    "guidedpls_coarse": "guided-PLS, coarse labels (128 regions)",
    "guidedpls_classbalanced": "guided-PLS, class-balanced C",
    "metadata_baseline": "metadata-only baseline (per-region mean)",
    "aggpca": "agg. PCA (union-category port, sensitivity)",
    "aggpca_ls": "agg. PCA LS (union-category port, sensitivity)",
    "aggpca_official": "metadata-aggregated PCA (official aggrPCA)",
    "aggpca_official_ls": "metadata-aggregated PCA, LS (official aggrPCA)",
    "qgw": ("OT-qGW (no valid output)" if best['qgw'] == "NA"
            else f"OT-qGW ({best['qgw']})"),
    "frlc": ("OT-FRLC (no valid output)" if best['frlc'] == "NA"
             else f"OT-FRLC (rank {best['frlc']})"),
    "lrgw": ("OT-LR-GW (no valid output)" if best['lrgw'] == "NA"
             else f"OT-LR-GW (rank {best['lrgw']})"),
    "ir_sum_rigid": "IR-ANTsPy (rigid, sum)",
    "ir_sum_affine": "IR-ANTsPy (affine, sum)",
    "ir_sum_sitk_rigid": "IR-SimpleITK (rigid, sum)",
    "ir_anat_rigid": "IR-ANTsPy (rigid, anatomy)",
    "ir_anat_affine": "IR-ANTsPy (affine, anatomy)",
    "ir_anat_sitk_rigid": "IR-SimpleITK (rigid, anatomy)",
}
# map bootstrap-table method names (which include the OT parameter) back
BOOT_NAME = {f"qgw ({best['qgw']})": "qgw", f"frlc ({best['frlc']})": "frlc",
             f"lrgw ({best['lrgw']})": "lrgw"}


def load():
    wide = pd.read_csv(TAB / f"{DATASET}_cc_per_pair_wide.csv")
    mci = pd.read_csv(TAB / f"{DATASET}_bootstrap_method_ci.csv")
    mci["method"] = mci["method"].replace(BOOT_NAME)
    dci = pd.read_csv(TAB / f"{DATASET}_bootstrap_diff_ci.csv")
    return wide, mci, dci


def fig_r1(wide, mci):
    mci = mci[mci.grid == MAIN_GRID].set_index("method")
    methods = [m for m in mci.sort_values("mean_cc_median",
                                          na_position="first").index
               if m in DISPLAY and (m in wide.columns or
                                    m == "guidedpls_replication")]
    methods = [m for m in methods if m != "guidedpls_replication"]
    fig, ax = plt.subplots(figsize=(9, 6.5), dpi=200)
    ypos = np.arange(len(methods))
    for i, m in enumerate(methods):
        vals = wide[m].values
        mean = vals.mean()
        lo, hi = mci.loc[m, ["mean_cc_ci_lo", "mean_cc_ci_hi"]]
        ax.barh(i, mean, color=COLORS[m], edgecolor="black", linewidth=0.6,
                height=0.62, zorder=2)
        med = mci.loc[m, "mean_cc_median"]
        ax.errorbar(med, i, xerr=[[max(med - lo, 0)], [max(hi - med, 0)]],
                    fmt="none", ecolor="black", elinewidth=1.4, capsize=3.5,
                    zorder=4)
        jitter = (np.random.default_rng(1).uniform(-0.17, 0.17, len(vals)))
        ax.scatter(vals, np.full(len(vals), i) + jitter, s=11,
                   facecolor="white", edgecolor="black", linewidth=0.45,
                   alpha=0.75, zorder=3)
    ax.set_yticks(ypos)
    ax.set_yticklabels([DISPLAY[m] for m in methods], fontsize=10.5)
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_xlabel("Pearson correlation, warped lipid marker vs target gene "
                  "marker", fontsize=11)
    ax.set_title(f"{TITLE[0]}: mean CC over {TITLE[1]}\n"
                 "bars = mean; whiskers = 95% spatial block-bootstrap CI "
                 "(10×10 blocks, B=2000); dots = individual pairs",
                 fontsize=10.5, loc="left")
    ax.grid(axis="x", color="0.9", linewidth=0.7, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / f"{DATASET}_R1_method_comparison.png",
                bbox_inches="tight")
    plt.close(fig)


def fig_r2(wide):
    fig, ax = plt.subplots(figsize=(5.4, 5.4), dpi=200)
    tcols = {"Mog": ("#1F78B4", "o"), "Sox10": ("#E66101", "^")}
    for t, (c, mk) in tcols.items():
        sub = wide[wide.target_marker == t]
        ax.scatter(sub["metadata_baseline"], sub["guidedpls"], s=42,
                   facecolor=c, edgecolor="black", linewidth=0.5, marker=mk,
                   label=f"target marker {t} (n=20 lipid pairs)", zorder=3,
                   alpha=0.9)
    lim = (-0.55, 0.85)
    ax.plot(lim, lim, color="0.4", linewidth=0.9, linestyle="--", zorder=1)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_aspect("equal")
    n_above = int((wide["guidedpls"] > wide["metadata_baseline"]).sum())
    ax.text(0.03, 0.97, f"guided-PLS higher: {n_above}/40 pairs",
            transform=ax.transAxes, va="top", fontsize=10)
    ax.set_xlabel("CC, metadata-only baseline (per-region source mean)",
                  fontsize=10.5)
    ax.set_ylabel("CC, guided-PLS", fontsize=10.5)
    ax.set_title("Paired per-marker-pair comparison\n(same target spots, "
                 "same markers; dashed line = equality)", fontsize=10.5,
                 loc="left")
    ax.legend(fontsize=9, loc="lower right", frameon=False)
    ax.grid(color="0.92", linewidth=0.6, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / f"{DATASET}_R2_guidedpls_vs_baseline.png",
                bbox_inches="tight")
    plt.close(fig)


def fig_r3(dci):
    dci = dci[dci.comparison.str.startswith("guidedpls -")].copy()
    dci["other"] = dci.comparison.str.replace("guidedpls - ", "", regex=False)
    dci["other"] = dci["other"].replace(BOOT_NAME)
    order = (dci[dci.grid == MAIN_GRID]
             .sort_values("diff_median")["other"].tolist())
    grids = ["6x6", "10x10", "14x14"]
    offs = {"6x6": -0.22, "10x10": 0.0, "14x14": 0.22}
    alpha = {"6x6": 0.45, "10x10": 1.0, "14x14": 0.45}
    fig, ax = plt.subplots(figsize=(8.5, 6.0), dpi=200)
    # intervals: the bootstrap percentile endpoints, drawn as-is (never
    # recentred); the dot is the OBSERVED difference from the original
    # data and may legitimately sit off an interval's centre
    for g in grids:
        sub = dci[dci.grid == g].set_index("other").loc[order]
        y = np.arange(len(order)) + offs[g]
        ax.hlines(y, sub["diff_ci_lo"], sub["diff_ci_hi"], color="black",
                  alpha=alpha[g], linewidth=1.3,
                  label=f"95% CI, {g} blocks"
                        + (" (main)" if g == MAIN_GRID else ""))
        for xe in ("diff_ci_lo", "diff_ci_hi"):
            ax.plot(sub[xe], y, marker="|", linestyle="none", color="black",
                    alpha=alpha[g], markersize=6)
    sub_m = dci[dci.grid == MAIN_GRID].set_index("other").loc[order]
    ax.plot(sub_m["obs_diff"], np.arange(len(order)), "o", color="black",
            markersize=4.5, zorder=5,
            label="observed difference (original data)")
    ax.axvline(0, color="#E41A1C", linewidth=1.0, linestyle="--")
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels([DISPLAY.get(m, m) for m in order], fontsize=10)
    ax.set_xlabel("Difference in mean CC (guided-PLS − method), "
                  "95% paired block-bootstrap CI", fontsize=10.5)
    ax.set_title(f"Paired method differences, {TITLE[0]} (B=2000, same "
                 "resampled blocks for all methods;\n95% paired "
                 "block-bootstrap percentile CIs)", fontsize=10.5,
                 loc="left")
    ax.legend(fontsize=9, frameon=False, loc="lower right")
    ax.grid(axis="x", color="0.92", linewidth=0.6, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / f"{DATASET}_R3_paired_differences.png",
                bbox_inches="tight")
    plt.close(fig)


def fig_r4():
    cat = pd.read_csv(TAB / f"{DATASET}_category_stats.csv")
    sv = pd.read_csv(TAB / f"{DATASET}_singular_values.csv")
    vs = pd.read_csv(TAB / f"{DATASET}_variant_summary.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), dpi=200)

    ax = axes[0]
    kind = np.where((cat.n_source_spots > 0) & (cat.n_target_spots > 0),
                    "shared",
                    np.where(cat.n_source_spots > 0, "source-only",
                             "target-only"))
    kcol = {"shared": "#1F78B4", "source-only": "#33A02C",
            "target-only": "#E66101"}
    for kname, c in kcol.items():
        m = kind == kname
        ax.scatter(cat.n_source_spots[m] + 1, cat.n_target_spots[m] + 1,
                   s=14, facecolor=c, edgecolor="black", linewidth=0.3,
                   alpha=0.8, label=f"{kname} (n={m.sum()})")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("source spots per region + 1", fontsize=10)
    ax.set_ylabel("target spots per region + 1", fontsize=10)
    ax.set_title("(a) Region sizes, 194 union categories", fontsize=10.5,
                 loc="left")
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")

    ax = axes[1]
    ax.scatter(cat.n_source_spots * cat.n_target_spots + 1,
               cat.contribution_share * 100, s=14, facecolor="#7570B3",
               edgecolor="black", linewidth=0.3, alpha=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("n_source × n_target per region + 1", fontsize=10)
    ax.set_ylabel("share of ‖C‖ contribution (%)", fontsize=10)
    top10 = cat.nlargest(10, "contribution_share").contribution_share.sum()
    r = np.corrcoef(np.log1p(cat.n_source_spots * cat.n_target_spots),
                    np.log1p(cat.contribution_to_M_fro))[0, 1]
    ax.set_title(f"(b) Per-region contribution to C\n(top-10 regions carry "
                 f"{100*top10:.0f}%; r_log = {r:.2f})", fontsize=10.5,
                 loc="left")

    ax = axes[2]
    styles = {"sv_original": ("guided-PLS (class sums)", "#E41A1C", "-"),
              "sv_classbalanced": ("class-balanced", "#F781BF", "--"),
              "sv_coarse": ("coarse labels", "#A65628", ":")}
    er = {row.variant.split(" ")[0]: row.effective_rank_M
          for row in vs.itertuples()}
    eranks = vs.set_index("variant")["effective_rank_M"]
    for col, (lab, c, ls) in styles.items():
        if col not in sv.columns:
            continue
        s = sv[col].dropna().values[:30]
        ax.plot(np.arange(1, len(s) + 1), s / s[0], color=c, linestyle=ls,
                linewidth=1.8, label=lab)
    txt = "\n".join(f"erank: {v:.1f}  ({k.split(' (')[0]})"
                    for k, v in eranks.items())
    ax.text(0.98, 0.95, txt, transform=ax.transAxes, ha="right", va="top",
            fontsize=8.5)
    ax.set_yscale("log")
    ax.set_xlabel("component", fontsize=10)
    ax.set_ylabel("singular value / max", fontsize=10)
    ax.set_title("(c) Spectrum of C (first 30)", fontsize=10.5, loc="left")
    ax.legend(fontsize=8.5, frameon=False, loc="lower left")

    for ax in axes:
        ax.grid(color="0.92", linewidth=0.6, zorder=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / f"{DATASET}_R4_category_imbalance.png",
                bbox_inches="tight")
    plt.close(fig)


def main():
    wide, mci, dci = load()
    fig_r1(wide, mci)
    if len(wide) > 4:          # paired scatter is pointless for 1 marker pair
        fig_r2(wide)
    fig_r3(dci)
    fig_r4()
    for f in sorted(FIG.glob(f"{DATASET}_R*.png")):
        print("wrote", f)


if __name__ == "__main__":
    main()
