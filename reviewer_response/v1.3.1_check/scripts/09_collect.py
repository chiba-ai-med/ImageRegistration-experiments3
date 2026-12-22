"""Assemble the final deliverables of the v1.3.1 check from work/:
  numerical_checks.csv   all stagewise comparisons + kNN neighbour changes
  cc_comparison.csv      per-pair CC under every condition, wide + diffs
  timing.csv             raw timings + per-condition median/IQR/speedup
Run from the repo root after scripts 01-08.
"""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path.cwd()
assert (ROOT / "CLAUDE.md").exists()
V = ROOT / "reviewer_response" / "v1.3.1_check"
W = V / "work"

# ---- numerical checks ----
parts = []
for f in ["toy_checks.csv", "251208_gpls_checks.csv", "kidney_gpls_checks.csv",
          "aggr_checks.csv"]:
    p = W / f
    if p.exists():
        parts.append(pd.read_csv(p))
checks = pd.concat(parts, ignore_index=True)
# neighbour-set rows
for f, src in [("251208_gpls_neighbours.csv", "guidedpls"),
               ("kidney_gpls_neighbours.csv", "guidedpls"),
               ("aggr_neighbours.csv", None)]:
    p = W / f
    if not p.exists():
        continue
    nb = pd.read_csv(p)
    for _, r in nb.iterrows():
        comp = (f"{src}_{r['comparison']}" if src
                else f"aggr_{r['method']}_{r['comparison']}")
        checks.loc[len(checks)] = dict(
            dataset=r["dataset"], comparison=comp,
            stage="kNN neighbour sets (fraction of spots changed)",
            n=r["n_spots"], n_nonfinite=0,
            max_abs_diff=r["frac_changed"], max_rel_diff=np.nan,
            n_outside_tol=r["n_changed"],
            verdict="完全一致" if r["n_changed"] == 0 else "差あり")
checks.to_csv(V / "numerical_checks.csv", index=False)

# ---- cc comparison ----
cc_parts = []
for ds in ["251208", "kidney"]:
    p = W / f"{ds}_gpls_cc.csv"
    if p.exists():
        g = pd.read_csv(p)
        g["method"] = "guidedpls"
        g = g.rename(columns={"chain": "condition"})
        cc_parts.append(g)
p = W / "aggr_cc.csv"
if p.exists():
    cc_parts.append(pd.read_csv(p))
cc = pd.concat(cc_parts, ignore_index=True)
wide = cc.pivot_table(index=["dataset", "method", "source_marker",
                             "target_marker"],
                      columns="condition", values="cc")
# reference column per method
ref = {"guidedpls": "old_stored", "aggpca": "A", "aggpca_ls": "A"}
for cond in wide.columns:
    pass
diffs = []
for (ds, m, sm, tm), r in wide.iterrows():
    base = r.get(ref[m], np.nan)
    row = dict(dataset=ds, method=m, source_marker=sm, target_marker=tm,
               **{f"cc_{c}": r[c] for c in wide.columns if pd.notna(r.get(c))})
    for c in wide.columns:
        if c != ref[m] and pd.notna(r.get(c)):
            row[f"diff_{c}_minus_ref"] = r[c] - base
    diffs.append(row)
pd.DataFrame(diffs).to_csv(V / "cc_comparison.csv", index=False)

# ---- timing ----
traws = [pd.read_csv(W / f) for f in
         ["251208_timing_raw.csv", "kidney_timing_raw.csv"]
         if (W / f).exists()]
if traws:
    t = pd.concat(traws, ignore_index=True)
    g = (t.groupby(["dataset", "task", "solver", "cortest"], dropna=False)
         ["elapsed_sec"]
         .agg(median="median",
              q1=lambda x: x.quantile(.25), q3=lambda x: x.quantile(.75),
              n="count").reset_index())
    # speedup = median(SVD) / median(QR), saved = median(SVD) - median(QR)
    sp = []
    for (ds, task, ct), sub in g.groupby(["dataset", "task", "cortest"],
                                         dropna=False):
        try:
            msvd = sub[sub.solver == "svd"]["median"].iloc[0]
            mqr = sub[sub.solver == "qr"]["median"].iloc[0]
            sp.append(dict(dataset=ds, task=task, cortest=ct,
                           median_svd=msvd, median_qr=mqr,
                           saved_sec=msvd - mqr, speed_ratio=msvd / mqr))
        except IndexError:
            pass
    t["kind"] = "raw"
    out = pd.concat([t, g.assign(kind="summary"),
                     pd.DataFrame(sp).assign(kind="speedup")],
                    ignore_index=True)
    out.to_csv(V / "timing.csv", index=False)

n_bad = int((checks.verdict == "差あり").sum())
print(f"numerical_checks.csv: {len(checks)} rows, 差あり={n_bad}")
print(checks[checks.verdict == "差あり"][
    ["dataset", "comparison", "stage", "max_abs_diff"]].to_string(index=False))
