"""Verify the observed per-pair CCs of the OT candidates against the
stored transfer values, pair by pair, and pin down where old and new
numbers diverge.

For every OT candidate (qGW x epsilon from the row-order-corrected
qgw_fixed/, FRLC x rank, LR-GW x rank) this reads ONLY the marker columns
of the stored warped matrix and compares four numbers per marker pair:

  cc_old       the stored cc.csv value (src/evaluate.R for frlc/lrgw,
               08_qgw_verify_fix.py for qgw) as read by 03
  cc_default   stable Pearson on pandas' DEFAULT float parsing
  cc_roundtrip stable Pearson on round-trip parsing (= R's strtod) —
               THE VERIFIED VALUE used by 03/04/05 downstream
  cc_fsum      high-precision reference (math.fsum) on the round-trip
               values — the correctness anchor for cc_roundtrip

Per source column it also records the number of missing values, the
number of distinct values, the value range and the relative SD, so a
quantisation-limited column (variation at the float64 rounding floor) is
identifiable rather than guessed.

Divergence staging: if cc_default != cc_roundtrip the difference enters
at PARSING; if cc_old != cc_fsum beyond tolerance while parsing agrees,
it enters in the original correlation implementation. cc_roundtrip must
agree with cc_fsum (asserted per pair, tol 1e-9) or the row is flagged.

Outputs:
  tables/{ds}_cc_observed_check.csv    per-pair comparison
  tables/{ds}_cc_observed_summary.csv  per-candidate means + verdict
Mode --crosscheck: after 03/04 have been rerun, machine-verifies that the
03 wide means, the 04 obs_mean_cc and (for R1/R3) the plotted inputs are
the same numbers.

Usage:
  python3 reviewer_response/scripts/14_cc_observed_verify.py <ds>
  python3 reviewer_response/scripts/14_cc_observed_verify.py <ds> --crosscheck
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")
mod03 = import_module("03_pairwise_cc_table")
import cc_stats

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = rep.ROOT
TABLES = ROOT / "reviewer_response" / "tables"
MK = rep.MARKERS[DATASET]
SRC, TGT = MK["source"], MK["target"]
TOL_IMPL = 1e-9        # cc_roundtrip vs fsum reference
TOL_OLD = 1e-6         # cc_old vs fsum: larger -> old value not reusable


def read_cols(path, want, precision):
    hdr = pd.read_csv(path, nrows=0)
    cols = list(hdr.columns)
    rcols = rep.r_make_names(cols)
    name_map = dict(zip(rcols, cols))
    use = [name_map[m] for m in want]
    df = pd.read_csv(path, usecols=use, float_precision=precision)
    return df[use].to_numpy(np.float64)


def candidates():
    base = ROOT / "output" / DATASET
    nb = ROOT / "reviewer_response" / "output" / DATASET
    for p in mod03.QGW_PARAMS:
        yield ("qgw", p, nb / "qgw_fixed" / p / "warped_markers.txt",
               nb / "qgw_fixed" / p / "cc.csv")
    for p in mod03.FRLC_PARAMS:
        yield ("frlc", p, base / "frlc" / p / "warped.txt",
               base / "frlc" / p / "cc.csv")
    for p in mod03.LRGW_PARAMS:
        yield ("lrgw", p, base / "lrgw" / p / "warped.txt",
               base / "lrgw" / p / "cc.csv")


def verify():
    print(f"[{DATASET}] loading target markers (round_trip) ...", flush=True)
    T = cc_stats.read_cols_roundtrip(
        ROOT / "data" / DATASET / "target" / "all_exp.csv",
        TGT, rep.r_make_names)
    n = T.shape[0]
    rows, summ = [], []
    for method, param, wpath, ccpath in candidates():
        tag = f"{method} {param}"
        if not wpath.exists():
            print(f"  {tag}: {wpath} MISSING — recorded, no values")
            summ.append({"method": method, "parameter": param,
                         "verdict": "missing_warped",
                         "note": str(wpath.relative_to(ROOT))})
            continue
        try:
            Wrt = read_cols(wpath, SRC, "round_trip")
        except (KeyError, ValueError) as e:
            print(f"  {tag}: unusable columns ({e}) — recorded")
            summ.append({"method": method, "parameter": param,
                         "verdict": "unusable_columns", "note": str(e)})
            continue
        if Wrt.shape[0] != n:
            print(f"  {tag}: {Wrt.shape[0]} rows != {n} — recorded")
            summ.append({"method": method, "parameter": param,
                         "verdict": "row_mismatch",
                         "note": f"{Wrt.shape[0]} != {n}"})
            continue
        Wdef = read_cols(wpath, SRC, None)        # default parser
        cc_rt = cc_stats.stable_pearson(Wrt, T)
        cc_def = cc_stats.stable_pearson(Wdef, T)
        old_long = mod03.read_cc(ccpath, method, param) if ccpath.exists() \
            else None
        old_map = {}
        if old_long is not None:
            for _, r in old_long.iterrows():
                # R-written cc.csv rownames carry literal quotes
                old_map[(str(r["source_marker"]).strip('"'),
                         r["target_marker"])] = r["cc"]
        parse_diff_vals = int(((Wdef != Wrt)
                               & ~(np.isnan(Wdef) & np.isnan(Wrt))).sum())
        col_stats = []
        for a, s in enumerate(SRC):
            col = Wrt[:, a]
            fin = col[np.isfinite(col)]
            nd = len(np.unique(fin)) if fin.size else 0
            rng_ = float(fin.max() - fin.min()) if fin.size else np.nan
            mu = float(fin.mean()) if fin.size else np.nan
            rel = (float(fin.std()) / abs(mu)) if fin.size and mu != 0 \
                else np.nan
            col_stats.append((int(np.isnan(col).sum()), nd, rng_, rel))
        for a, s in enumerate(SRC):
            n_miss, nd, rng_, rel = col_stats[a]
            for b, t in enumerate(TGT):
                fs = cc_stats.fsum_pearson(Wrt[:, a], T[:, b])
                old = old_map.get((s, t), np.nan)
                rows.append({
                    "method": method, "parameter": param,
                    "source_marker": s, "target_marker": t,
                    "cc_old": old,
                    "cc_default_parse": cc_def[a, b],
                    "cc_roundtrip": cc_rt[a, b],
                    "cc_fsum": fs,
                    "abs_old_minus_fsum": abs(old - fs),
                    "abs_rt_minus_fsum": abs(cc_rt[a, b] - fs),
                    "abs_default_minus_rt": abs(cc_def[a, b] - cc_rt[a, b]),
                    "n_missing_src": n_miss, "n_distinct_src": nd,
                    "range_src": rng_, "rel_sd_src": rel,
                    "n_parse_diff_values_file": parse_diff_vals})
        sub = [r for r in rows if r["method"] == method
               and r["parameter"] == param]
        both = [r for r in sub if np.isfinite(r["cc_old"])
                and np.isfinite(r["cc_fsum"])]
        max_old = max((r["abs_old_minus_fsum"] for r in both),
                      default=np.nan)
        max_rt = max((r["abs_rt_minus_fsum"] for r in sub
                      if np.isfinite(r["abs_rt_minus_fsum"])),
                     default=np.nan)
        n_def = sum(np.isfinite(r["cc_roundtrip"]) for r in sub)
        if n_def == 0:
            verdict = "undefined"
        elif np.isfinite(max_old) and max_old <= TOL_OLD \
                and len(both) == len(sub):
            verdict = "old_ok"
        else:
            verdict = "replace_with_verified"
        # First-divergence stage, decided from evidence rather than from
        # the mere existence of parse differences:
        # - "no_legacy_cc": no stored cc.csv value exists -> the old value
        #   cannot be checked (history, not a defect of the current data);
        # - "parse_only": the old value IS reproduced from the current
        #   warped file under default parsing (|old - cc_default| <= TOL)
        #   -> the divergence really is the float parser;
        # - "not_reproduced_from_current_warped": the old value matches
        #   neither parsing of the stored warped values -> it was computed
        #   against something else (e.g. a pre-rerun output). No further
        #   cause is asserted here.
        stage = ""
        if verdict == "replace_with_verified":
            if len(both) == 0:
                stage = "no_legacy_cc"
            else:
                max_old_vs_def = max(
                    abs(r["cc_old"] - r["cc_default_parse"]) for r in sub
                    if np.isfinite(r["cc_old"])
                    and np.isfinite(r["cc_default_parse"]))
                stage = ("parse_only" if max_old_vs_def <= TOL_OLD
                         else "not_reproduced_from_current_warped")
        def _nm(vals):
            vals = [v for v in vals if np.isfinite(v)]
            return float(np.mean(vals)) if vals else np.nan
        mean_old = _nm([r["cc_old"] for r in sub])
        mean_rt = _nm([r["cc_roundtrip"] for r in sub])
        summ.append({"method": method, "parameter": param,
                     "n_pairs_defined": n_def,
                     "mean_cc_old": mean_old, "mean_cc_verified": mean_rt,
                     "max_abs_old_minus_fsum": max_old,
                     "max_abs_rt_minus_fsum": max_rt,
                     "n_parse_diff_values_file": parse_diff_vals,
                     "first_divergence_stage": stage,
                     "verdict": verdict, "note": ""})
        flag = "" if (np.isnan(max_rt) or max_rt < TOL_IMPL) else \
            "  ** roundtrip vs fsum disagree **"
        print(f"  {tag}: old {mean_old:+.6f} verified {mean_rt:+.6f} "
              f"(|old-fsum|max {max_old:.2e}, parse diffs "
              f"{parse_diff_vals}) -> {verdict}{flag}", flush=True)
    pd.DataFrame(rows).to_csv(
        TABLES / f"{DATASET}_cc_observed_check.csv", index=False)
    pd.DataFrame(summ).to_csv(
        TABLES / f"{DATASET}_cc_observed_summary.csv", index=False)
    bad = [r for r in rows if np.isfinite(r["abs_rt_minus_fsum"])
           and r["abs_rt_minus_fsum"] > TOL_IMPL]
    print(f"wrote {DATASET}_cc_observed_{{check,summary}}.csv; "
          f"{len(bad)} pair(s) where float64 stable != fsum reference")
    assert not bad, "stable float64 Pearson deviates from fsum reference"


def crosscheck():
    """03 wide means == 04 obs_mean_cc == figure inputs, per method."""
    wide = pd.read_csv(TABLES / f"{DATASET}_cc_per_pair_wide.csv")
    mci = pd.read_csv(TABLES / f"{DATASET}_bootstrap_method_ci.csv")
    dci = pd.read_csv(TABLES / f"{DATASET}_bootstrap_diff_ci.csv")
    mci = mci[mci.grid == "10x10"].set_index("method")
    gp = None
    worst, fails = 0.0, []
    for m in mci.index:
        base = m.split(" (")[0]
        if base not in wide.columns:
            continue
        wmean = np.nanmean(wide[base].to_numpy())
        obs = mci.loc[m, "obs_mean_cc"]
        if base == "guidedpls":
            gp = obs
        dev = abs(wmean - obs)
        worst = max(worst, dev) if np.isfinite(dev) else worst
        status = "OK" if (dev < 1e-6 or (np.isnan(wmean) and np.isnan(obs))) \
            else "MISMATCH"
        if status != "OK":
            fails.append(m)
        print(f"  {m:28s} wide-mean {wmean:+.6f}  04-obs {obs:+.6f}  "
              f"{status}")
    # R3 dots: obs_diff must equal guidedpls obs - method obs
    for _, r in dci[dci.grid == "10x10"].iterrows():
        a, b = r["comparison"].split(" - ")
        if a != "guidedpls" or gp is None:
            continue
        if b not in mci.index:
            continue
        want = gp - mci.loc[b, "obs_mean_cc"]
        if np.isfinite(want) and abs(r["obs_diff"] - want) > 1e-9:
            fails.append(f"diff {r['comparison']}")
            print(f"  MISMATCH obs_diff {r['comparison']}: "
                  f"{r['obs_diff']} vs {want}")
    print(f"crosscheck: max |wide-mean - 04 obs| = {worst:.3g}; "
          f"{len(fails)} failure(s)")
    if fails:
        raise SystemExit(f"crosscheck failures: {fails}")


if __name__ == "__main__":
    if "--crosscheck" in sys.argv:
        crosscheck()
    else:
        verify()
