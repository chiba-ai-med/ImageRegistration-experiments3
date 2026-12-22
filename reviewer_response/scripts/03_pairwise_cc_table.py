"""Collect per-marker-pair Pearson correlations for every method into one
long-format table (reviewer request: show per-pair values, not just the mean).

Reads the cached cc.csv of every published method (output/{ds}/...) plus the
reviewer-response additions (reviewer_response/output/{ds}/...). Nothing is
recomputed; cc.csv files are the ones already used for Fig 3B.

Outputs:
  tables/{ds}_cc_per_pair_long.csv   method, parameter, source_marker,
                                     target_marker, cc
  tables/{ds}_cc_per_pair_wide.csv   40 pair rows x method columns
                                     (best parameter per OT method)
  tables/{ds}_cc_method_summary.csv  per-method mean/sd/median/min/max + n

Usage: python3 reviewer_response/scripts/03_pairwise_cc_table.py [dataset]
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "reviewer_response" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

TARGETS = {"251208": ["Mog", "Sox10"], "kidney": ["Slc27a2"]}[DATASET]

QGW_PARAMS = ["1E+8", "1E+9", "1E+10", "1E+11", "1E+12", "1E+13", "1E+14"]
FRLC_PARAMS = ["10", "20", "30", "50"]
LRGW_PARAMS = ["10", "20", "30", "50"]
IR_METHODS = ["ir_sum_rigid", "ir_sum_affine", "ir_sum_sitk_rigid",
              "ir_anat_rigid", "ir_anat_affine", "ir_anat_sitk_rigid"]
NEW_METHODS = ["metadata_baseline", "guidedpls_classbalanced",
               "guidedpls_coarse", "guidedpls_replication",
               "aggpca", "aggpca_ls",            # union-194 sensitivity port
               "aggpca_official", "aggpca_official_ls"]  # guidedPLS::aggrPCA


def read_cc(path, method, param):
    df = pd.read_csv(path, header=None, sep=r"\s+", engine="python")
    df.columns = ["source_marker"] + TARGETS
    # cc.csv rownames carry literal quotes ("HexCer.36.1.O2.1"); strip
    # them so marker names are uniform across all tables
    df["source_marker"] = df["source_marker"].astype(str).str.strip('"')
    long = df.melt(id_vars="source_marker", var_name="target_marker",
                   value_name="cc")
    long.insert(0, "method", method)
    long.insert(1, "parameter", param)
    return long


def main():
    rows = []
    base = ROOT / "output" / DATASET
    nb = ROOT / "reviewer_response" / "output" / DATASET
    # qGW: row-order-corrected values (08_qgw_verify_fix.py); the pre-fix
    # cc.csv under output/ compared misaligned rows and must not be used
    for p in QGW_PARAMS:
        f = nb / "qgw_fixed" / p / "cc.csv"
        if not f.exists():
            raise FileNotFoundError(
                f"{f} missing: run 08_qgw_verify_fix.py {DATASET}")
        rows.append(read_cc(f, "qgw", p))
    # frlc / lrgw legacy cc.csv files are read only as "history": their
    # values are stale (evaluated against pre-rerun warped outputs) and
    # every value is replaced below from the verified check table. A
    # missing legacy file is therefore tolerated for these methods — it
    # only means the old value cannot be cross-checked (no_legacy_cc).
    for m, params in (("frlc", FRLC_PARAMS), ("lrgw", LRGW_PARAMS)):
        for p in params:
            f = base / m / p / "cc.csv"
            if f.exists():
                rows.append(read_cc(f, m, p))
    for m in IR_METHODS:
        rows.append(read_cc(base / m / "cc.csv", m, ""))
    # guided-PLS: kidney uses the effective-rank rule (3 informative
    # components; the stored 4-component result is a diagnostic), brain is
    # unchanged (effective rank 118 >= 18)
    if DATASET == "kidney":
        rows.append(read_cc(nb / "guidedpls_effrank" / "cc.csv",
                            "guidedpls", ""))
    else:
        rows.append(read_cc(base / "guidedpls" / "cc.csv", "guidedpls", ""))
    for m in NEW_METHODS:
        f = nb / m / "cc.csv"
        if f.exists():
            rows.append(read_cc(f, m, ""))
    long = pd.concat(rows, ignore_index=True)

    # Overlay the VERIFIED observed values (14_cc_observed_verify.py:
    # round-trip parsing + numerically stable Pearson, cross-checked
    # against an fsum high-precision reference) for every OT candidate
    # present in the check table, so that this table, 04's observed
    # columns and the R1/R3 figures all carry the same number per
    # (method, parameter, pair). The stored cc.csv files are NOT touched;
    # old-vs-new differences live in {ds}_cc_observed_check.csv.
    long["cc_source"] = "cc.csv"
    chk_path = TABLES / f"{DATASET}_cc_observed_check.csv"
    sum_path = TABLES / f"{DATASET}_cc_observed_summary.csv"
    # The verified check/summary tables (14_cc_observed_verify.py) are
    # REQUIRED and authoritative for every OT candidate: without them the
    # stale cc.csv values would silently re-enter the aggregation.
    for p in (chk_path, sum_path):
        if not p.exists():
            raise FileNotFoundError(
                f"{p} missing — run 14_cc_observed_verify.py {DATASET} "
                "first; refusing to aggregate OT values from the stale "
                "cc.csv files")
    chk = pd.read_csv(chk_path, dtype={"parameter": str})
    summ = pd.read_csv(sum_path, dtype={"parameter": str})
    expected = ([("qgw", p) for p in QGW_PARAMS]
                + [("frlc", p) for p in FRLC_PARAMS]
                + [("lrgw", p) for p in LRGW_PARAMS])
    errs = []
    scand = list(zip(summ["method"], summ["parameter"]))
    for c in expected:
        n = scand.count(c)
        if n == 0:
            errs.append(f"summary lacks candidate {c}")
        elif n > 1:
            errs.append(f"summary lists candidate {c} {n} times")
    for c in set(scand) - set(expected):
        errs.append(f"summary has unexpected candidate {c}")
    VALID = {"old_ok", "replace_with_verified"}
    verdict = dict(zip(scand, summ["verdict"]))
    note = dict(zip(scand, summ["note"].fillna("")))
    # per-candidate pair sets in the check table: unique, and identical
    # across all valid candidates
    ckey = list(zip(chk["method"], chk["parameter"],
                    chk["source_marker"], chk["target_marker"]))
    dup = pd.Series(ckey).duplicated()
    if dup.any():
        errs.append(f"check table has {int(dup.sum())} duplicate "
                    f"(method,parameter,pair) rows, e.g. "
                    f"{ckey[int(np.flatnonzero(dup)[0])]}")
    pair_sets = {}
    for (m, p), g in chk.groupby(["method", "parameter"]):
        pair_sets[(m, p)] = set(zip(g["source_marker"], g["target_marker"]))
    valid_cands = [c for c in expected if verdict.get(c) in VALID]
    ref_pairs = None
    for c in valid_cands:
        if c not in pair_sets:
            errs.append(f"candidate {c} is valid in the summary but has "
                        "no rows in the check table")
            continue
        if ref_pairs is None:
            ref_pairs, ref_c = pair_sets[c], c
        elif pair_sets[c] != ref_pairs:
            errs.append(f"candidate {c} covers {len(pair_sets[c])} pairs "
                        f"but {ref_c} covers {len(ref_pairs)}")
    for c in set(pair_sets) - set(valid_cands):
        errs.append(f"check table has rows for {c} which the summary "
                    f"marks '{verdict.get(c, 'absent')}'")
    if errs:
        raise SystemExit(
            f"[{DATASET}] verified-table reconciliation failed; nothing "
            "written:\n  " + "\n  ".join(errs))

    vmap = {k: v for k, v in zip(ckey, chk["cc_roundtrip"])}
    # overlay verified values onto the legacy rows
    key = list(zip(long["method"], long["parameter"].astype(str),
                   long["source_marker"], long["target_marker"]))
    hit = [k in vmap for k in key]
    long.loc[hit, "cc"] = [vmap[k] for k, h in zip(key, hit) if h]
    long.loc[hit, "cc_source"] = "verified_recompute"
    # candidates that are valid but have no legacy rows at all (cc.csv
    # deleted/never written): adopt the verified values directly — a
    # missing old file blocks the cross-check, not the verified result
    covered = set(k[:2] for k, h in zip(key, hit) if h)
    add = []
    for c in valid_cands:
        if c not in covered:
            g = chk[(chk["method"] == c[0]) & (chk["parameter"] == c[1])]
            add.append(pd.DataFrame({
                "method": c[0], "parameter": c[1],
                "source_marker": g["source_marker"].values,
                "target_marker": g["target_marker"].values,
                "cc": g["cc_roundtrip"].values,
                "cc_source": "verified_recompute(no_legacy_cc)"}))
            print(f"candidate {c}: no legacy cc.csv rows — verified "
                  "values adopted directly")
    if add:
        long = pd.concat([long] + add, ignore_index=True)
    # explicitly invalid candidates: their stale cc.csv numbers (if any
    # survived into `long`) must not be aggregated — set cc to NA with the
    # recorded reason. NA here means "no valid output", not a CC of 0.
    for c in expected:
        if verdict.get(c) not in VALID:
            m = (long["method"] == c[0]) & \
                (long["parameter"].astype(str) == c[1])
            long.loc[m, "cc"] = np.nan
            long.loc[m, "cc_source"] = \
                f"invalid:{verdict.get(c)}({note.get(c)})"
    # any legacy OT row the check table does not cover and the summary
    # does not invalidate would be a silent re-entry path — forbid it
    ot = long["method"].isin(["qgw", "frlc", "lrgw"])
    stale = ot & (long["cc_source"] == "cc.csv")
    if stale.any():
        raise SystemExit(
            f"[{DATASET}] {int(stale.sum())} OT rows (e.g. "
            f"{long.loc[stale, ['method', 'parameter']].iloc[0].tolist()}) "
            "are neither verified nor explicitly invalidated")
    n_rep = int(np.sum(hit))
    print(f"overlaid {n_rep} verified observed values from {chk_path.name}")
    long.to_csv(TABLES / f"{DATASET}_cc_per_pair_long.csv", index=False)

    # best parameter per OT method by mean cc (documented choice for the
    # paired comparisons; pooled-over-parameters stats are also reported).
    # Only parameters with a valid (non-NaN) mean CC are candidates; if a
    # method has none (kidney LR-GW: degenerate output at every rank),
    # record "NA" — downstream consumers must then skip the method rather
    # than read a nonexistent/unusable file.
    best = {}
    for m in ["qgw", "frlc", "lrgw"]:
        g = (long[long.method == m].groupby("parameter")["cc"]
             .mean().dropna().sort_values(ascending=False))
        if len(g) == 0:
            best[m] = "NA"
            print(f"best parameter for {m}: NA "
                  "(no parameter with a valid mean cc)")
            continue
        best[m] = g.index[0]
        print(f"best parameter for {m}: {best[m]} (mean cc {g.iloc[0]:.4f})")

    sel = long[((~long.method.isin(["qgw", "frlc", "lrgw"]))
                | (long.apply(lambda r: r["parameter"] == best.get(r["method"]),
                              axis=1)))]
    wide = sel.pivot_table(index=["source_marker", "target_marker"],
                           columns="method", values="cc")
    wide.to_csv(TABLES / f"{DATASET}_cc_per_pair_wide.csv")

    summ = (long.groupby("method")["cc"]
            .agg(["mean", "std", "median", "min", "max", "count"])
            .sort_values("mean", ascending=False))
    summ.to_csv(TABLES / f"{DATASET}_cc_method_summary.csv")
    print(summ.round(3))
    with open(TABLES / f"{DATASET}_best_ot_params.txt", "w") as fh:
        for m, p in best.items():
            fh.write(f"{m}\t{p}\n")


if __name__ == "__main__":
    main()
