"""Shared helper: build an N-colour palette with maximal visual distinctness.

Used by both `render_slices.py` (anatomy slice plots) and
`render_anatomy_legend.py` (the stand-alone Suppl. Fig. S1/S2 legends), so
that the colour assignment for the i-th category matches across slice and
legend.

Strategy:
- `tab20` (20) + `tab20b` (20) + `tab20c` (20) → 60 categorical colours
- For categories 60+ : evenly-spaced hues in HSV, jittered saturation and
  value so neighbouring entries are not pure spectrum-cycle dupes.
"""
from __future__ import annotations

import matplotlib
import numpy as np
from matplotlib.colors import hsv_to_rgb


def distinct_colors(n: int):
    """Return a list of N RGBA tuples with maximal visual distinctness."""
    if n <= 0:
        return []
    if n == 1:
        return [matplotlib.colormaps["tab20"](0)]
    out = []
    # 1) tab20 / tab20b / tab20c → 60 categorical colours
    base = ["tab20", "tab20b", "tab20c"]
    for name in base:
        cmap = matplotlib.colormaps[name]
        for i in range(20):
            if len(out) >= n:
                break
            out.append(cmap(i))
        if len(out) >= n:
            break
    if len(out) >= n:
        return out[:n]
    # 2) HSV-based extension for the remaining categories
    remaining = n - len(out)
    # Evenly-spaced hues, but offset so we don't land on the same hues as tab20*
    hues = (np.linspace(0, 1, remaining, endpoint=False) + 0.013) % 1.0
    # Cycle saturation / value so adjacent entries differ even at similar hue
    sat_cycle = [0.85, 0.65, 0.95, 0.55, 0.75]
    val_cycle = [0.95, 0.75, 0.65, 0.85, 0.55]
    for i, h in enumerate(hues):
        s = sat_cycle[i % len(sat_cycle)]
        v = val_cycle[i % len(val_cycle)]
        r, g, b = hsv_to_rgb([h, s, v])
        out.append((r, g, b, 1.0))
    return out[:n]
