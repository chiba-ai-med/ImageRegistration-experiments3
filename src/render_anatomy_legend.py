"""Render a stand-alone anatomy-colour legend for a given dataset.

Reads `data/{dataset}/source/anatomy.csv` (one-hot encoded), maps category
columns to colours using the same `tab20` palette used by
`src/render_slices.py`, and writes a grid legend (rows × cols auto-tuned to
fit all categories).

Usage:
    python3 src/render_anatomy_legend.py <dataset> <out_path> [ncol] [fontsize]
        dataset  ∈ {251208, kidney}
        ncol     optional; auto-picks 1 for ≤6 cats, otherwise ~sqrt(n)
        fontsize optional; defaults: 8 (>100 cats), 10 (>20), 12 (≤20)
"""
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd


def render(dataset, out_path, ncol=None, fontsize=None):
    df = pd.read_csv(f"data/{dataset}/source/anatomy.csv")
    cats = list(df.columns)
    n = len(cats)
    cmap = matplotlib.colormaps["tab20"].resampled(n)
    colours = [cmap(i) for i in range(n)]

    if ncol is None:
        ncol = 1 if n <= 6 else max(2, min(10, math.ceil(math.sqrt(n / 3))))
    nrow = math.ceil(n / ncol)

    # Width per column ~ longest label × font width; rough heuristic
    max_label_len = max(len(c) for c in cats)
    if fontsize is None:
        fontsize = 8 if n > 100 else (10 if n > 20 else 12)
    col_w = max(2.0, max_label_len * fontsize * 0.012)
    row_h = max(0.18, fontsize * 0.028)
    fig_w = col_w * ncol + 0.5
    fig_h = row_h * nrow + 0.3

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=150)
    handles = [mpatches.Patch(color=colours[i], label=cats[i]) for i in range(n)]
    ax.legend(handles=handles, loc="center", frameon=False, fontsize=fontsize,
              ncol=ncol, handletextpad=0.4, columnspacing=1.0,
              labelspacing=0.4)
    ax.axis("off")
    fig.savefig(out_path, dpi=150, transparent=True,
                bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    print(f"wrote {out_path} ({n} categories, {nrow}×{ncol} grid)")


if __name__ == "__main__":
    dataset, out_path = sys.argv[1], sys.argv[2]
    ncol = int(sys.argv[3]) if len(sys.argv) > 3 else None
    fontsize = int(sys.argv[4]) if len(sys.argv) > 4 else None
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    render(dataset, out_path, ncol=ncol, fontsize=fontsize)
