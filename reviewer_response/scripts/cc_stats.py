"""Shared numerical core for observed and bootstrap Pearson statistics.

Used by 04_spatial_block_bootstrap.py, 13_bootstrap_stats_test.py and
14_cc_observed_verify.py so that the per-pair table (03), the bootstrap
observed columns (04) and the figures (05) all consume one verified value
per (method, parameter, pair).

Rules implemented here:
- CSV columns are parsed with float_precision="round_trip" (correctly
  rounded, matching R's strtod) and explicitly reordered to the requested
  marker order — pandas' usecols alone returns file order.
- Before any sums, each column is shifted by its first finite value. For
  near-constant columns the residuals are exact (Sterbenz), which removes
  the catastrophic cancellation of uncentred sums of squares.
- A column whose finite values are ALL identical has no defined Pearson
  correlation: NA, never 0 — in the direct value, under identity weights,
  and in every bootstrap replicate. The same applies per replicate when
  the selected blocks contain only one distinct value (no fake positive
  variance from rounding).
- Percentile CIs are reported only when at least half of the replicates
  are valid (B=2000: 999 valid -> NA, 1000 -> computed); otherwise the
  quantiles AND the bootstrap median are NA while observed values, when
  defined, are kept.
"""
import math

import numpy as np
import pandas as pd


# ---------------------------------------------------------------- reading
def read_cols_roundtrip(path, want, r_make_names):
    """Read columns `want` (R-mangled names) from a CSV whose header may be
    raw or already mangled; return float64 array in exactly `want` order.

    Raises KeyError if a requested column is absent and ValueError if the
    mangled header names are not unique for the requested columns."""
    hdr = pd.read_csv(path, nrows=0)
    cols = list(hdr.columns)
    rcols = r_make_names(cols)
    counts = {}
    for c in rcols:
        counts[c] = counts.get(c, 0) + 1
    name_map = dict(zip(rcols, cols))
    use = []
    for m in want:
        if m not in name_map:
            raise KeyError(f"{path}: no column maps to {m!r}")
        if counts[m] > 1:
            raise ValueError(f"{path}: mangled name {m!r} is not unique")
        use.append(name_map[m])
    df = pd.read_csv(path, usecols=use, float_precision="round_trip")
    df = df[use]                      # usecols returns file order; reorder
    return df.to_numpy(np.float64)


# ------------------------------------------------------------ preparation
def shift_columns(M):
    """Subtract each column's first finite value (an exact float64, so the
    subtraction is exact for clustered values). Returns (shifted, const)
    where const marks columns whose finite values are all identical
    (Pearson undefined) or that have fewer than 2 finite values."""
    M = np.asarray(M, dtype=np.float64)
    n, k = M.shape
    finite = np.isfinite(M)
    has = finite.any(axis=0)
    first = np.where(has, M[np.argmax(finite, axis=0), np.arange(k)], 0.0)
    out = M - first
    with np.errstate(invalid="ignore"):
        resid_max = np.nanmax(np.abs(np.where(finite, out, np.nan)),
                              axis=0, initial=0.0)
    const = (~has) | (finite.sum(axis=0) < 2) | (resid_max == 0.0)
    return out, const


# --------------------------------------------------------------- observed
def stable_pearson(A, T):
    """Per-pair Pearson of A's columns vs T's columns on the full data.
    float64, shift-then-centre; exactly-constant columns -> NaN."""
    As, ca = shift_columns(A)
    Ts, ct = shift_columns(T)
    Ac = As - np.nanmean(As, axis=0, keepdims=True)
    Tc = Ts - np.nanmean(Ts, axis=0, keepdims=True)
    Am = np.where(np.isfinite(Ac), Ac, 0.0)
    Tm = np.where(np.isfinite(Tc), Tc, 0.0)
    # NaN propagation: a pair with any NaN in either column is NaN
    nan_a = ~np.isfinite(Ac).all(axis=0)
    nan_t = ~np.isfinite(Tc).all(axis=0)
    va = (Am ** 2).sum(axis=0)
    vt = (Tm ** 2).sum(axis=0)
    denom = np.sqrt(va[:, None] * vt[None, :])
    num = Am.T @ Tm
    with np.errstate(divide="ignore", invalid="ignore"):
        cc = np.where(denom > 0, num / denom, np.nan)
    cc[ca, :] = np.nan
    cc[:, ct] = np.nan
    cc[nan_a, :] = np.nan
    cc[:, nan_t] = np.nan
    return cc


def fsum_pearson(x, y):
    """High-precision reference Pearson (math.fsum on shifted float64
    values; pairs with NaN are excluded is NOT done — NaN poisons, matching
    stable_pearson's whole-column convention). NaN if undefined."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        return float("nan")
    n = len(x)
    if n < 2:
        return float("nan")
    xs = (x - x[0]).tolist()
    ys = (y - y[0]).tolist()
    mx = math.fsum(xs) / n
    my = math.fsum(ys) / n
    xc = [v - mx for v in xs]
    yc = [v - my for v in ys]
    vx = math.fsum(v * v for v in xc)
    vy = math.fsum(v * v for v in yc)
    if min(x.tolist()) == max(x.tolist()) or \
            min(y.tolist()) == max(y.tolist()):
        return float("nan")
    if vx <= 0 or vy <= 0:
        return float("nan")
    return math.fsum(a * b for a, b in zip(xc, yc)) / math.sqrt(vx * vy)


# ------------------------------------------------------------- bootstrap CI
def ci_from_reps(x, B):
    """95% percentile CI over bootstrap replicates. Only finite replicates
    count; if fewer than half of B are valid, the quantiles AND the median
    are NA (B=2000: 999 valid -> NA, 1000 -> computed).
    Returns (lo, med, hi, n_valid)."""
    x = np.asarray(x, dtype=np.float64)
    ok = np.isfinite(x)
    nv = int(ok.sum())
    if nv < B // 2 or nv == 0:
        return np.nan, np.nan, np.nan, nv
    lo, med, hi = np.percentile(x[ok], [2.5, 50, 97.5])
    return lo, med, hi, nv
