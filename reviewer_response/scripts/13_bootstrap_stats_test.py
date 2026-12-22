"""Synthetic unit tests for the block-bootstrap statistics in
04_spatial_block_bootstrap.py.

Covers, with explicit row expansion as the reference:
- plain signal, identity weights (every block once) == direct Pearson;
- fixed resample WITH duplicate blocks == direct Pearson on the
  explicitly expanded rows (known positive and negative correlations);
- near-constant signal on a large constant offset: the OLD uncentred
  block sums (Sx2 - Sx^2/n without prior centring) lose the correlation
  to cancellation — kept as a regression test that the old formula fails
  and the centred implementation agrees with the direct value;
- an exactly constant column -> correlation undefined -> NaN (not 0);
- NaN in one method's column -> NaN for that pair only.

Run:  python3 reviewer_response/scripts/13_bootstrap_stats_test.py
"""
import sys
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
bb = import_module("04_spatial_block_bootstrap")

failures = []


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        failures.append(name)


def direct_pearson(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if x.size < 2 or x.std() == 0 or y.std() == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


def old_uncentred(A, T, ids, nblocks, W):
    """The pre-fix aggregation: identical code path but WITHOUT the
    global centring (regression reference)."""
    n, K = A.shape
    cnt = np.bincount(ids, minlength=nblocks).astype(float)
    SA = np.zeros((nblocks, K)); SA2 = np.zeros((nblocks, K))
    ST = np.zeros((nblocks, T.shape[1])); ST2 = np.zeros_like(ST)
    np.add.at(SA, ids, A); np.add.at(SA2, ids, A ** 2)
    np.add.at(ST, ids, T); np.add.at(ST2, ids, T ** 2)
    out = np.empty((W.shape[0], K, T.shape[1]))
    for j in range(T.shape[1]):
        S = np.zeros((nblocks, K))
        np.add.at(S, ids, A * T[:, [j]])
        out[:, :, j] = bb.corr_from_stats(
            (W @ cnt)[:, None], W @ SA, W @ SA2,
            (W @ ST)[:, [j]], (W @ ST2)[:, [j]], W @ S)
    return out


rng = np.random.default_rng(42)
n, nblocks = 240, 12
ids = rng.integers(0, nblocks, n)
ones = np.ones((1, nblocks))

# ---- T1: plain signals, identity weights == direct Pearson -------------
t = rng.normal(size=(n, 1))
a_pos = 0.8 * t[:, 0] + 0.6 * rng.normal(size=n)       # positive corr
a_neg = -0.5 * t[:, 0] + rng.normal(size=n)            # negative corr
A = np.c_[a_pos, a_neg]
got = bb.bootstrap_cc(A, t, ids, nblocks, 1, W=ones)[0]
want = np.array([[direct_pearson(a_pos, t[:, 0])],
                 [direct_pearson(a_neg, t[:, 0])]])
check("T1 identity weights reproduce direct Pearson (+/- signs)",
      np.allclose(got, want, atol=1e-12) and want[0, 0] > 0 > want[1, 0])

# ---- T2: fixed resample with duplicates == explicitly expanded rows ----
Wdup = rng.multinomial(nblocks, np.full(nblocks, 1 / nblocks), size=3
                       ).astype(float)
got = bb.bootstrap_cc(A, t, ids, nblocks, 3, W=Wdup)
ok = True
for r in range(3):
    rows = np.concatenate([np.repeat(np.flatnonzero(ids == blk),
                                     int(Wdup[r, blk]))
                           for blk in range(nblocks)]) \
        if Wdup[r].sum() else np.array([], int)
    for k, col in enumerate([a_pos, a_neg]):
        ok &= np.isclose(got[r, k, 0],
                         direct_pearson(col[rows], t[rows, 0]), atol=1e-10)
check("T2 duplicated-block resamples == expanded-row direct Pearson", ok)

# ---- T3: near-constant on a large offset (the FRLC failure mode) -------
tiny = 1e8 + 1e-4 * t[:, 0] + 1e-4 * rng.normal(size=n)
A3 = np.c_[tiny]
want3 = direct_pearson(tiny, t[:, 0])
new3 = bb.bootstrap_cc(A3, t, ids, nblocks, 1, W=ones)[0, 0, 0]
old3 = old_uncentred(A3, t, ids, nblocks, ones)[0, 0, 0]
check("T3a centred aggregation matches direct on offset data "
      f"(want {want3:.4f}, got {new3:.4f})",
      np.isclose(new3, want3, atol=1e-8))
check("T3b REGRESSION: uncentred (old) formula is wrong here "
      f"(old {old3!r})",
      (not np.isfinite(old3)) or abs(old3 - want3) > 1e-3)

# ---- T4: exactly constant column -> NaN, never 0 ------------------------
A4 = np.full((n, 1), 7.5)
got4 = bb.bootstrap_cc(A4, t, ids, nblocks, 1, W=ones)[0, 0, 0]
check("T4 constant column gives NaN (undefined), not 0",
      np.isnan(got4))

# ---- T5: NaN in one column poisons only that pair -----------------------
A5 = np.c_[a_pos.copy(), a_neg]
A5[3, 0] = np.nan
got5 = bb.bootstrap_cc(A5, t, ids, nblocks, 1, W=ones)[0]
check("T5 NaN input -> NaN for that pair, other pair unaffected",
      np.isnan(got5[0, 0]) and np.isclose(got5[1, 0], want[1, 0],
                                          atol=1e-12))

# ---- T6: bar-plot summary distinguishes true-0 / single-obs / all-missing
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "rcb", Path(__file__).resolve().parents[2] / "src/render_cc_barplot.py")
_rcb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_rcb)
_data = {"true_zero": [0.0, 0.0, 0.0], "single": [0.5],
         "all_missing": [float("nan")] * 2, "normal": [0.1, 0.3]}
_m, _s, _n = _rcb.summarize(_data, methods=list(_data))
check("T6 summarize: true 0 kept as 0 (not NA)",
      _m[0] == 0.0 and _s[0] == 0.0 and _n[0] == 3)
check("T6 summarize: single observation -> SD undefined (NaN), mean kept",
      _m[1] == 0.5 and np.isnan(_s[1]) and _n[1] == 1)
check("T6 summarize: all missing -> NA slot (NaN mean), never 0",
      np.isnan(_m[2]) and _n[2] == 0)

print()
if failures:
    print(f"{len(failures)} TEST(S) FAILED: {failures}")
    raise SystemExit(1)
print("ALL BOOTSTRAP-STATS TESTS PASSED")
