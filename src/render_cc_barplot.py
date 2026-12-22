"""Regenerate the per-method CC bar plot (Fig3B brain / Fig3C kidney).

Reads output/{dataset}/{method}/.../cc.csv for all methods listed in the
original src/plot_cc.R; aggregates mean ± SD across all (parameter, marker)
combinations per method; emits a wide / short bar plot with a separate
legend file. PNGs land at the destination paths passed on the command line.

Usage:
    python3 src/render_cc_barplot.py <dataset> <out_bar> <out_legend>

Example:
    python3 src/render_cc_barplot.py 251208 plot/Figures/main/Fig3B_brain_cc_summary.png plot/Figures/main/Fig3B_brain_cc_summary_legend.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import sys
from pathlib import Path


METHODS = [
    "ir_sum_rigid", "ir_sum_affine", "ir_sum_sitk_rigid",
    "ir_anat_rigid", "ir_anat_affine", "ir_anat_sitk_rigid",
    "qgw", "frlc", "lrgw",
    "guidedpls",
]
COLORS = {
    "qgw": "#1B9E77", "frlc": "#D95F02", "lrgw": "#7570B3",
    "ir_sum_rigid": "#E7298A", "ir_sum_affine": "#66A61E",
    "ir_sum_sitk_rigid": "#E6AB02",
    "ir_anat_rigid": "#A6761D", "ir_anat_affine": "#666666",
    "ir_anat_sitk_rigid": "#1F78B4",
    "guidedpls": "#E41A1C",
}
DISPLAY_NAMES = {
    "qgw":                "OT-qGW",
    "frlc":               "OT-FRLC",
    "lrgw":               "OT-LR-GW",
    "ir_sum_rigid":       "IR-ANTsPy (rigid, sum)",
    "ir_sum_affine":      "IR-ANTsPy (affine, sum)",
    "ir_sum_sitk_rigid":  "IR-SimpleITK (rigid, sum)",
    "ir_anat_rigid":      "IR-ANTsPy (rigid, anatomy)",
    "ir_anat_affine":     "IR-ANTsPy (affine, anatomy)",
    "ir_anat_sitk_rigid": "IR-SimpleITK (rigid, anatomy)",
    "guidedpls":          "guided-PLS",
}
QGW_PARAMS = ["1E+8", "1E+9", "1E+10", "1E+11", "1E+12", "1E+13", "1E+14"]
FRLC_PARAMS = ["10", "20", "30", "50"]
LRGW_PARAMS = ["10", "20", "30", "50"]


def _read_cc(path):
    df = pd.read_csv(path, header=None, sep=r"\s+", engine="python")
    return df.iloc[:, 1:].values.flatten()


# qGW correlations come from the row-order-corrected outputs
# (reviewer_response/scripts/08_qgw_verify_fix.py); the pre-fix cc.csv under
# output/ compared warped rows against the wrong target spots.
QGW_FIXED = "reviewer_response/output/{dataset}/qgw_fixed/{p}/cc.csv"
# kidney guided-PLS uses the effective-rank rule (3 informative components;
# see reviewer_response/scripts/11_guidedpls_effrank.R); brain is unchanged.
GUIDEDPLS_EFFRANK = \
    "reviewer_response/output/kidney/guidedpls_effrank/cc.csv"
# FRLC / LR-GW: the stored cc.csv files (2026-03) predate the regenerated
# warped.txt files (2026-05) and are stale. The verified observed values
# recomputed from the stored transfer values live in
# reviewer_response/tables/{ds}_cc_observed_check.csv
# (14_cc_observed_verify.py) and are REQUIRED here — no fallback to the
# stale files.
OBSERVED_CHECK = "reviewer_response/tables/{dataset}_cc_observed_check.csv"


OBSERVED_SUMMARY = "reviewer_response/tables/{dataset}_cc_observed_summary.csv"
_VALID_VERDICTS = {"old_ok", "replace_with_verified"}


def _verified_cc(dataset, method, param):
    """Verified per-pair CCs for one OT candidate.

    An empty result is allowed ONLY when the summary table explicitly
    marks the candidate invalid (e.g. kidney LR-GW: missing/degenerate
    output) — then it contributes no values, never a fabricated 0. A
    candidate simply absent from the check table without such a verdict
    is an inconsistency (e.g. a partially (re)generated table) and is an
    error, not an NA."""
    chk = pd.read_csv(OBSERVED_CHECK.format(dataset=dataset),
                      dtype={"parameter": str})
    sub = chk[(chk.method == method) & (chk.parameter == str(param))]
    if len(sub) == 0:
        summ = pd.read_csv(OBSERVED_SUMMARY.format(dataset=dataset),
                           dtype={"parameter": str})
        srow = summ[(summ.method == method)
                    & (summ.parameter == str(param))]
        if len(srow) == 1 and srow["verdict"].iloc[0] not in _VALID_VERDICTS:
            return np.array([], dtype=float)   # explicitly invalid
        raise SystemExit(
            f"[{dataset}] {method}/{param}: no rows in the check table "
            "and no invalidating verdict in the summary — rerun "
            "14_cc_observed_verify.py before plotting")
    return sub["cc_roundtrip"].to_numpy(dtype=float)


def _collect(dataset):
    out = {}
    for p in QGW_PARAMS:
        out.setdefault("qgw", []).extend(
            _read_cc(QGW_FIXED.format(dataset=dataset, p=p)))
    for p in FRLC_PARAMS:
        out.setdefault("frlc", []).extend(_verified_cc(dataset, "frlc", p))
    for p in LRGW_PARAMS:
        out.setdefault("lrgw", []).extend(_verified_cc(dataset, "lrgw", p))
    for m in METHODS:
        if m in ("qgw", "frlc", "lrgw"):
            continue
        if m == "guidedpls" and dataset == "kidney":
            out[m] = list(_read_cc(GUIDEDPLS_EFFRANK))
            continue
        out[m] = list(_read_cc(f"output/{dataset}/{m}/cc.csv"))
    return out


def summarize(data, methods=METHODS):
    """Per-method mean / SD / n over valid (finite) values.

    Distinguishes three cases the old code conflated:
    - no valid value at all  -> mean NaN, sd NaN, n 0  (bar shown as NA)
    - a true mean of 0       -> mean 0.0 (bar of height 0, not NA)
    - a single valid value   -> mean set, sd NaN (no error bar: SD of one
      observation is undefined, not 0)
    """
    means, sds, ns = [], [], []
    for m in methods:
        vals = np.asarray(data[m], dtype=float)
        vals = vals[np.isfinite(vals)]
        ns.append(vals.size)
        means.append(vals.mean() if vals.size else np.nan)
        sds.append(vals.std(ddof=1) if vals.size > 1 else np.nan)
    return np.asarray(means), np.asarray(sds), np.asarray(ns)


def render(dataset, out_bar, out_legend):
    data = _collect(dataset)
    means, sds, ns = summarize(data)

    fig, ax = plt.subplots(figsize=(10, 3.5), dpi=150)
    xpos = np.arange(len(METHODS))
    ax.bar(xpos, np.where(np.isfinite(means), means, 0.0),
           color=[COLORS[m] for m in METHODS],
           edgecolor="black", linewidth=0.5)
    has_sd = np.isfinite(means) & np.isfinite(sds)
    ax.errorbar(xpos[has_sd], means[has_sd], yerr=sds[has_sd],
                fmt="none", ecolor="black", elinewidth=1.5, capsize=4)
    ylo, yhi = ax.get_ylim()
    for i, m in enumerate(METHODS):
        if not np.isfinite(means[i]):
            # all parameter settings degenerate: mark as NA, do not plot 0
            ax.text(xpos[i], 0.04 * (yhi - ylo), "NA", ha="center",
                    va="bottom", fontsize=12, color="0.35")
    # Strip x-axis tick labels; mapping is provided by the shared legend strip
    ax.set_xticks(xpos)
    ax.set_xticklabels([])
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("CC", fontsize=16)
    ax.tick_params(axis="y", labelsize=14)
    ax.axhline(0, color="black", linewidth=0.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_bar, dpi=150, transparent=True, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out_bar}")

    # Horizontal legend strip with formal display names; 4 rows × 3 cols
    # (10 entries fill 4×3 = 12 slots with 2 empty) so longer labels fit
    # at readable font sizes
    fig, ax = plt.subplots(figsize=(10, 2.6), dpi=150)
    handles = [mpatches.Patch(color=COLORS[m], label=DISPLAY_NAMES[m])
               for m in METHODS]
    ax.legend(handles=handles, loc="center", frameon=False, fontsize=14,
              ncol=3, handletextpad=0.5, columnspacing=1.5,
              labelspacing=0.6)
    ax.axis("off")
    fig.savefig(out_legend, dpi=150, transparent=True, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out_legend}")


if __name__ == "__main__":
    dataset, out_bar, out_legend = sys.argv[1], sys.argv[2], sys.argv[3]
    Path(out_bar).parent.mkdir(parents=True, exist_ok=True)
    render(dataset, out_bar, out_legend)
