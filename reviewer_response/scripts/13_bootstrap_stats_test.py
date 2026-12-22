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

# ---- T7: an exactly constant column is NA everywhere, never a rounding
# artifact (direct, identity weights, resampled replicates; both sides)
import cc_stats
n7 = 177369
A7 = np.column_stack([np.full(n7, 0.1), np.arange(n7, dtype=float)])
T7 = np.arange(n7, dtype=float)[:, None]
ids7 = np.arange(n7) % 91
obs7 = cc_stats.stable_pearson(A7, T7)
one7 = bb.bootstrap_cc(A7, T7, ids7, 91, 1, W=np.ones((1, 91)))[0]
W7 = np.random.default_rng(7).multinomial(91, np.full(91, 1 / 91), size=8
                                          ).astype(float)
rep7 = bb.bootstrap_cc(A7, T7, ids7, 91, 8, W=W7)
check("T7a constant source column: direct NA, increasing column +1",
      np.isnan(obs7[0, 0]) and np.isclose(obs7[1, 0], 1.0))
check("T7b constant column: identity weights NA, increasing +1",
      np.isnan(one7[0, 0]) and np.isclose(one7[1, 0], 1.0))
check("T7c constant column: NA in every resampled replicate",
      np.isnan(rep7[:, 0, 0]).all() and np.isfinite(rep7[:, 1, 0]).all())
Tc7 = np.full((n7, 1), 0.1)
check("T7d constant TARGET column: NA on direct and identity",
      np.isnan(cc_stats.stable_pearson(A7[:, [1]], Tc7)[0, 0])
      and np.isnan(bb.bootstrap_cc(A7[:, [1]], Tc7, ids7, 91, 1,
                                   W=np.ones((1, 91)))[0, 0, 0]))

# ---- T8: tiny variance on a large offset is NOT discarded — it must match
# the EXACT Pearson of the stored float64 values (Fraction arithmetic)
import math
from fractions import Fraction


def exact_pearson(x, y):
    """Exact rational Pearson of the stored float64 values; only the final
    division/sqrt is done in float (relative error ~1e-16)."""
    fx = [Fraction(float(v)) for v in x]
    fy = [Fraction(float(v)) for v in y]
    nn = len(fx)
    mx = sum(fx) / nn; my = sum(fy) / nn
    xc = [v - mx for v in fx]; yc = [v - my for v in fy]
    vx = sum(v * v for v in xc); vy = sum(v * v for v in yc)
    if vx == 0 or vy == 0:
        return float("nan")
    num = sum(a * b for a, b in zip(xc, yc))
    return float(num) / math.sqrt(float(vx) * float(vy))
rng8 = np.random.default_rng(42)
y8 = rng8.standard_normal(240)
A8 = np.column_stack([y8, 0.1 + 1e-16 * y8])
T8 = y8[:, None]
ids8 = np.arange(240) % 12
want8 = exact_pearson(A8[:, 1], y8)          # exact, on stored floats
obs8 = cc_stats.stable_pearson(A8, T8)
one8 = bb.bootstrap_cc(A8, T8, ids8, 12, 1, W=np.ones((1, 12)))[0]
check(f"T8a quantised column kept, matches exact Pearson ({want8:.6f})",
      np.isfinite(want8) and abs(obs8[1, 0] - want8) < 1e-9
      and abs(one8[1, 0] - want8) < 1e-9)
check("T8b fsum reference agrees with exact Fraction Pearson",
      abs(cc_stats.fsum_pearson(A8[:, 1], y8) - want8) < 1e-12)
check("T8c sign reversal reproduced exactly",
      np.isclose(cc_stats.stable_pearson(-A8[:, [0]], T8)[0, 0], -1.0))
A8n = A8.copy(); A8n[5, 0] = np.nan
obs8n = cc_stats.stable_pearson(A8n, T8)
check("T8d NaN mixed in -> that pair NA, quantised pair unaffected",
      np.isnan(obs8n[0, 0]) and abs(obs8n[1, 0] - want8) < 1e-9)

# ---- T9: constant only under resampling -> NA for that replicate only,
# and no fake positive variance from duplicated blocks
rng9 = np.random.default_rng(9)
ids9 = np.arange(40) // 10                    # 4 blocks of 10
col9 = np.where(ids9 == 0, rng9.standard_normal(40), 5.0)
A9 = np.column_stack([col9])
T9 = rng9.standard_normal((40, 1))
W9 = np.array([[0., 2., 1., 1.],              # only constant blocks
               [1., 1., 1., 1.]])             # includes the varying block
r9 = bb.bootstrap_cc(A9, T9, ids9, 4, 2, W=W9)
rows9 = np.concatenate([np.repeat(np.flatnonzero(ids9 == b), int(W9[1, b]))
                        for b in range(4)])
want9 = direct_pearson(col9[rows9], T9[rows9, 0])
check("T9a replicate with only constant blocks -> NA (no fake variance)",
      np.isnan(r9[0, 0, 0]))
check("T9b replicate including variation matches expanded direct Pearson",
      np.isclose(r9[1, 0, 0], want9, atol=1e-10))

# ---- T10: unified CI rule — fewer than half valid -> quantiles AND
# median NA; exactly half -> computed; n_valid reported
x10 = np.concatenate([np.random.default_rng(10).standard_normal(999),
                      np.full(1001, np.nan)])
lo, med, hi, nv = cc_stats.ci_from_reps(x10, 2000)
check("T10a 999/2000 valid -> lo/med/hi all NA, n_valid=999",
      np.isnan(lo) and np.isnan(med) and np.isnan(hi) and nv == 999)
x10b = np.concatenate([np.random.default_rng(11).standard_normal(1000),
                       np.full(1000, np.nan)])
lo, med, hi, nv = cc_stats.ci_from_reps(x10b, 2000)
check("T10b 1000/2000 valid -> CI computed, n_valid=1000",
      np.isfinite([lo, med, hi]).all() and nv == 1000)

# ---- T11: CSV round-trip parsing returns the exact float64 of the
# printed decimals (parity with R's strtod)
import tempfile, os
vals11 = [0.1 + 1e-16 * k for k in range(-3, 4)] + [4.670686573829103]
with tempfile.TemporaryDirectory() as td:
    p11 = os.path.join(td, "x.csv")
    with open(p11, "w") as fh:
        fh.write("v\n")
        for v in vals11:
            fh.write(f"{v:.17g}\n")           # more digits than shortest
    import pandas as pd
    rt = pd.read_csv(p11, float_precision="round_trip")["v"].to_numpy()
    want11 = np.array([float(f"{v:.17g}") for v in vals11])
    check("T11 round_trip parse == correctly rounded float64 of the text",
          np.array_equal(rt, want11))

# ---- T12: 14 must handle an undefined default-parser correlation.
classify = import_module("14_cc_observed_verify").replacement_stage
matched = dict(cc_old=0.25, cc_default_parse=0.25, cc_fsum=0.5)
collapsed = dict(matched, cc_default_parse=np.nan)
unmatched = "not_reproduced_from_current_warped"
check("T12a kidney-like single pair: default CC undefined",
      classify([collapsed]) == unmatched)
check("T12b partial coverage cannot establish a parsing-only discrepancy",
      classify([matched, collapsed]) == unmatched)
check("T12c default parser reproduces every old CC",
      classify([matched]) == "parse_only")
check("T12d no legacy CC available",
      classify([dict(collapsed, cc_old=np.nan)]) == "no_legacy_cc")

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
