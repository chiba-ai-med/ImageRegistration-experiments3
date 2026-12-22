"""Render all method-comparison slice panels in supplementary/representative_panels/.

Reads each method's warped.txt and plots the evaluation marker on target
coordinates. Used to regenerate every slice at a consistent point size
without going through the R pipeline.

Brain marker:  HexCer.42.1.O2  (warped.txt col label "HexCer 42:1;O2"; actual name varies)
Kidney marker: FA.22.6         (warped.txt col label "FA 22:6")
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import sys
from pathlib import Path


METHODS_BRAIN = [
    ("01_ir_sum_rigid",       "ir_sum_rigid",      False),
    ("02_ir_sum_affine",      "ir_sum_affine",     False),
    ("03_ir_sum_sitk_rigid",  "ir_sum_sitk_rigid", False),
    ("04_ir_anat_rigid",      "ir_anat_rigid",     False),
    ("05_ir_anat_affine",     "ir_anat_affine",    False),
    ("06_ir_anat_sitk_rigid", "ir_anat_sitk_rigid",False),
    ("07_qGW",  "reviewer_response/output/251208/qgw_fixed/1E+11/warped_markers.txt", False),
    # OT panels show the per-method best-mean-CC setting from
    # reviewer_response/tables/{ds}_best_ot_params.txt (verified values);
    # _check_methods_against_best() enforces this at render time
    ("08_FRLC",               "frlc/20",           False),
    ("09_LR-GW",              "lrgw/20",           False),
    ("10_guidedPLS",          "guidedpls",         False),
]
# Kidney: LR-GW absent (degenerate); slot 09 intentionally skipped
METHODS_KIDNEY = [
    ("01_ir_sum_rigid",       "ir_sum_rigid",      False),
    ("02_ir_sum_affine",      "ir_sum_affine",     False),
    ("03_ir_sum_sitk_rigid",  "ir_sum_sitk_rigid", False),
    ("04_ir_anat_rigid",      "ir_anat_rigid",     False),
    ("05_ir_anat_affine",     "ir_anat_affine",    False),
    ("06_ir_anat_sitk_rigid", "ir_anat_sitk_rigid",False),
    ("07_qGW",  "reviewer_response/output/kidney/qgw_fixed/1E+10/warped_markers.txt", False),
    ("08_FRLC",               "frlc/20",           False),
    # kidney guided-PLS: effective-rank rule (3 informative components),
    # same source as FigS2b and the bootstrap CIs; the 4-component
    # output/kidney/guidedpls/warped.txt is a diagnostic and must not be
    # used here (no fallback)
    ("10_guidedPLS",
     "reviewer_response/output/kidney/guidedpls_effrank/warped_markers.txt",
     False),
]


def _check_methods_against_best(dataset, methods):
    """The OT slice panels must show the same best-mean-CC setting as the
    tables/figures. Compare each OT entry against
    reviewer_response/tables/{ds}_best_ot_params.txt and refuse to render
    on any mismatch; a method whose best is NA must have no panel entry."""
    best_path = Path(f"reviewer_response/tables/{dataset}_best_ot_params.txt")
    best = {}
    for line in best_path.read_text().splitlines():
        if line.strip():
            m, p = line.split("\t")
            best[m] = p
    panel = {}
    for label, subpath, _ in methods:
        if label == "07_qGW":
            panel["qgw"] = subpath.split("/qgw_fixed/")[1].split("/")[0]
        elif label == "08_FRLC":
            panel["frlc"] = subpath.split("/")[-1]
        elif label == "09_LR-GW":
            panel["lrgw"] = subpath.split("/")[-1]
    errs = []
    for m in ("qgw", "frlc", "lrgw"):
        want = best.get(m)
        have = panel.get(m)
        if want == "NA":
            if have is not None:
                errs.append(f"{m}: best is NA but panel uses '{have}'")
        elif want is None:
            errs.append(f"{m}: missing from {best_path}")
        elif have is None:
            errs.append(f"{m}: best is '{want}' but no panel entry exists")
        elif have != want:
            errs.append(f"{m}: panel uses '{have}' but best_ot_params says '{want}'")
    if errs:
        raise SystemExit(f"[{dataset}] panel/best_ot_params mismatch: " + "; ".join(errs))


def _coords(x, y, dataset):
    """Apply per-dataset target coordinate transform."""
    if dataset == "251208":
        y_flipped = y.max() - y + 1
        return x, -y_flipped
    elif dataset == "kidney":
        return -y, -x
    raise ValueError(dataset)


def _resolve_column(df_cols, marker):
    """Match a column whose name corresponds to the evaluation marker."""
    if marker in df_cols:
        return marker
    # Some warped.txt use space/colon naming: "HexCer 42:1;O2" vs marker "HexCer.42.1.O2"
    target = marker.replace(".", " ", 1).replace(".", ":", 1).replace(".", ";", 1)
    if target in df_cols:
        return target
    # Fall back to substring match
    matches = [c for c in df_cols if marker.replace(".", "").replace(":", "").replace(";", "")
               in c.replace(" ", "").replace(":", "").replace(";", "")]
    if matches:
        return matches[0]
    raise KeyError(f"could not find column for {marker} in warped.txt columns")


def render(dataset, methods, marker, s):
    _check_methods_against_best(dataset, methods)
    name = "brain" if dataset == "251208" else dataset
    out_dir = Path(f"plot/Figures/supplementary/representative_panels/{name}")
    out_dir.mkdir(parents=True, exist_ok=True)
    only = globals().get("ONLY_LABEL")
    if only and not any(lbl == only for lbl, _, _ in methods) \
            and only != "00_source":
        return                       # nothing to render for this dataset
    x = pd.read_csv(f"data/{dataset}/target/x.csv", header=None).iloc[:, 0].values
    y = pd.read_csv(f"data/{dataset}/target/y.csv", header=None).iloc[:, 0].values
    xc, yc = _coords(x, y, dataset)

    if only and only != "00_source":
        _render_methods(dataset, methods, marker, s, out_dir, xc, yc, only)
        return

    # source panel (00_source) — render from original source coords
    sx = pd.read_csv(f"data/{dataset}/source/x.csv", header=None).iloc[:, 0].values
    sy = pd.read_csv(f"data/{dataset}/source/y.csv", header=None).iloc[:, 0].values
    src_df = pd.read_csv(f"data/{dataset}/source/all_exp.csv")
    src_col = _resolve_column(src_df.columns, marker)
    sz = src_df[src_col].values
    if dataset == "251208":
        # brain source uses same transform as target
        sy_flipped = sy.max() - sy + 1
        sxc, syc = sx, -sy_flipped
    else:  # kidney source
        sxc, syc = sy, -sx
    out = out_dir / "method_comparison_alignment_00_source.png"
    fig, ax = plt.subplots(figsize=(12, 12), dpi=100)
    ax.scatter(sxc, syc, c=sz, cmap="viridis", s=s,
               marker="o", linewidths=0, edgecolors="none")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_aspect("equal")
    fig.savefig(out, dpi=100, transparent=True, bbox_inches="tight", pad_inches=0)
    plt.close(fig)
    print(f"  wrote {out}", flush=True)

    # per-method panels
    only = globals().get("ONLY_LABEL")
    _render_methods(dataset, methods, marker, s, out_dir, xc, yc, only)


def _render_methods(dataset, methods, marker, s, out_dir, xc, yc, only):
    for label, subpath, _ in methods:
        if only and label != only:
            continue
        # entries may name a reviewer_response file directly (the
        # row-order-corrected qGW and the effective-rank kidney guided-PLS);
        # these exact files are required — no fallback to output/
        if subpath.startswith("reviewer_response/"):
            warped_path = subpath
        else:
            warped_path = f"output/{dataset}/{subpath}/warped.txt"
        try:
            df = pd.read_csv(warped_path)
        except FileNotFoundError:
            print(f"  SKIP {label}: {warped_path} missing", flush=True)
            continue
        try:
            col = _resolve_column(df.columns, marker)
        except KeyError:
            print(f"  SKIP {label}: column for {marker} not found", flush=True)
            continue
        z = df[col].values
        if len(z) != len(xc):
            raise ValueError(f"{label}: {len(z)} rows in {warped_path} != "
                             f"{len(xc)} target spots")
        out = out_dir / f"method_comparison_alignment_{label}.png"
        fig, ax = plt.subplots(figsize=(12, 12), dpi=100)
        ax.scatter(xc, yc, c=z, cmap="viridis", s=s,
                   marker="o", linewidths=0, edgecolors="none")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.set_aspect("equal")
        fig.savefig(out, dpi=100, transparent=True, bbox_inches="tight", pad_inches=0)
        plt.close(fig)
        print(f"  wrote {out}", flush=True)


if __name__ == "__main__":
    s_brain = int(sys.argv[1]) if len(sys.argv) > 1 else 50
    s_kidney = int(sys.argv[2]) if len(sys.argv) > 2 else 180
    ONLY_LABEL = sys.argv[3] if len(sys.argv) > 3 else None
    only_ds = sys.argv[4] if len(sys.argv) > 4 else None
    if only_ds in (None, "251208"):
        render("251208", METHODS_BRAIN, "HexCer.42.1.O2", s_brain)
    if only_ds in (None, "kidney"):
        render("kidney", METHODS_KIDNEY, "FA.22.6",       s_kidney)
