"""Class-imbalance and granularity sensitivity analysis of guided-PLS
(reviewer request: categories with more spots contribute more to the
cross-association matrix M; effect of label granularity; effective rank).

Variants computed (none overwrite the published guidedPLS result):
  1. guidedpls_classbalanced : category rows of YX divided by class size
     (class MEANS instead of class SUMS) before column standardisation,
     i.e. every anatomy category enters M with equal weight.
  2. guidedpls_coarse        : CCF cortical-layer labels merged into their
     parent area (", layer X" suffix stripped; 194 -> 128 categories),
     original sum weighting. Uses the CCF hierarchy only - no arbitrary merges.

Also written:
  tables/{ds}_category_stats.csv        per-category spot counts + contribution to M
  tables/{ds}_variant_summary.csv       CC summary + effective rank per variant
  tables/{ds}_singular_values.csv       spectra of M per variant

Usage: python3 reviewer_response/scripts/02_guidedpls_variants.py [dataset]
"""
import re
import sys
import numpy as np
import pandas as pd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = rep.ROOT
OUTBASE = ROOT / "reviewer_response" / "output" / DATASET
TABLES = ROOT / "reviewer_response" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)


def effective_rank(S, tol_frac=0.01):
    """exp(entropy) effective rank + count of sv > tol_frac * max."""
    p = S / S.sum()
    p = p[p > 0]
    erank = float(np.exp(-(p * np.log(p)).sum()))
    ngood = int((S > tol_frac * S.max()).sum())
    return erank, ngood


def run_variant(name, X1, X2, Y1, Y2, feat1, feat2, mk, class_balanced=False):
    scoreX1, scoreX2, S, M, YX1s, YX2s = rep.guided_pls_scores(
        X1, X2, Y1, Y2, class_balanced=class_balanced)
    warped, idx = rep.knn_warp(scoreX1, scoreX2, X1, rep.R_PARAM,
                               rep.K_PARAM, d=S)
    cc = rep.cor_combination(warped, X2, feat1, feat2,
                             mk["source"], mk["target"])
    outdir = OUTBASE / name
    outdir.mkdir(parents=True, exist_ok=True)
    if DATASET == "kidney":
        # kidney matrices are trimmed to marker columns to save disk
        # (reviewer_response convention); never leave a full warped.txt
        # next to warped_markers.txt, downstream readers prefer the former
        i1 = [feat1.index(m) for m in mk["source"]]
        pd.DataFrame(warped[:, i1], columns=mk["source"]).to_csv(
            outdir / "warped_markers.txt", index=False)
    else:
        pd.DataFrame(warped, columns=feat1).to_csv(outdir / "warped.txt",
                                                   index=False)
    with open(outdir / "cc.csv", "w") as fh:
        for s in mk["source"]:
            vals = " ".join(repr(float(cc.loc[s, t])) for t in mk["target"])
            fh.write(f'"{s}" {vals}\n')
    erank, ngood = effective_rank(S)
    print(f"[{name}] mean CC = {cc.values.mean():.4f}  "
          f"erank(M) = {erank:.1f}  sv>1%max: {ngood}")
    return cc, S, M, YX1s, YX2s


def main():
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(DATASET)
    mk = rep.MARKERS[DATASET]
    cats = [str(c) for c in cats]
    n1c = Y1.sum(axis=0)
    n2c = Y2.sum(axis=0)

    # ---- original (replication; also provides YX for contribution table) ----
    cc0, S0, M0, YX1s, YX2s = run_variant(
        "guidedpls_replication", X1, X2, Y1, Y2, feat1, feat2, mk)

    # per-category contribution to M = sum_c outer(yx1s_c, yx2s_c):
    # Frobenius norm of category c's term = ||yx1s_c|| * ||yx2s_c||
    contrib = np.linalg.norm(YX1s, axis=1) * np.linalg.norm(YX2s, axis=1)
    cat_df = pd.DataFrame({
        "category": cats,
        "n_source_spots": n1c.astype(int),
        "n_target_spots": n2c.astype(int),
        "contribution_to_M_fro": contrib,
        "contribution_share": contrib / contrib.sum(),
    }).sort_values("contribution_to_M_fro", ascending=False)
    cat_df.to_csv(TABLES / f"{DATASET}_category_stats.csv", index=False)
    r_contrib = np.corrcoef(np.log1p(n1c * n2c), np.log1p(contrib))[0, 1]
    shared = (n1c > 0) & (n2c > 0)
    print(f"categories: {len(cats)} (shared {int(shared.sum())}, "
          f"source-only {int(((n1c>0)&(n2c==0)).sum())}, "
          f"target-only {int(((n1c==0)&(n2c>0)).sum())})")
    print(f"corr[log(1+n1c*n2c), log(1+contribution)] = {r_contrib:.3f}")
    top10 = cat_df.head(10)["contribution_share"].sum()
    print(f"top-10 categories carry {100*top10:.1f}% of total contribution")

    # ---- class-balanced variant ----
    cc_bal, S_bal, *_ = run_variant(
        "guidedpls_classbalanced", X1, X2, Y1, Y2, feat1, feat2, mk,
        class_balanced=True)

    # ---- coarse-granularity variant (CCF layer-stripped hierarchy) ----
    coarse_map = [re.sub(r",\s*[Ll]ayer\s+\S+$", "", c) for c in cats]
    coarse_cats = sorted(set(coarse_map))
    if len(coarse_cats) == len(cats):
        print("no hierarchical (layer) structure in labels; "
              "skipping coarse variant")
        rows = []
        for name, cc, S, q in [
                ("guidedpls (original, class-sum weighting)", cc0, S0, len(cats)),
                ("guidedpls_classbalanced (equal category weight)", cc_bal,
                 S_bal, len(cats))]:
            er, ng = effective_rank(S)
            rows.append({"variant": name, "n_categories": q,
                         "mean_CC": cc.values.mean(),
                         "median_CC": np.median(cc.values),
                         "min_CC": cc.values.min(), "max_CC": cc.values.max(),
                         "effective_rank_M": er, "n_sv_gt_1pct_max": ng,
                         "rank_bound_min(p1,p2,q)": min(len(feat1),
                                                        len(feat2), q)})
        pd.DataFrame(rows).to_csv(TABLES / f"{DATASET}_variant_summary.csv",
                                  index=False)
        pd.DataFrame({"component": np.arange(1, len(S0) + 1),
                      "sv_original": S0, "sv_classbalanced": S_bal}
                     ).to_csv(TABLES / f"{DATASET}_singular_values.csv",
                              index=False)
        print("wrote variant_summary, category_stats, singular_values tables")
        return
    G = np.zeros((len(cats), len(coarse_cats)))
    for i, cm in enumerate(coarse_map):
        G[i, coarse_cats.index(cm)] = 1.0
    Y1c = Y1 @ G
    Y2c = Y2 @ G
    print(f"coarse labels: {len(cats)} -> {len(coarse_cats)} categories")
    cc_coarse, S_coarse, *_ = run_variant(
        "guidedpls_coarse", X1, X2, Y1c, Y2c, feat1, feat2, mk)

    # ---- summaries ----
    rows = []
    for name, cc, S, q in [
            ("guidedpls (original, class-sum weighting)", cc0, S0, len(cats)),
            ("guidedpls_classbalanced (equal category weight)", cc_bal, S_bal, len(cats)),
            ("guidedpls_coarse (layers merged, 128 categories)", cc_coarse, S_coarse, len(coarse_cats))]:
        er, ng = effective_rank(S)
        rows.append({
            "variant": name, "n_categories": q,
            "mean_CC": cc.values.mean(), "median_CC": np.median(cc.values),
            "min_CC": cc.values.min(), "max_CC": cc.values.max(),
            "effective_rank_M": er, "n_sv_gt_1pct_max": ng,
            "rank_bound_min(p1,p2,q)": min(len(feat1), len(feat2), q)})
    pd.DataFrame(rows).to_csv(TABLES / f"{DATASET}_variant_summary.csv",
                              index=False)

    svdf = pd.DataFrame({
        "component": np.arange(1, len(S0) + 1),
        "sv_original": S0,
        "sv_classbalanced": S_bal,
        "sv_coarse": np.pad(S_coarse, (0, len(S0) - len(S_coarse)),
                            constant_values=np.nan),
    })
    svdf.to_csv(TABLES / f"{DATASET}_singular_values.csv", index=False)
    print("wrote variant_summary, category_stats, singular_values tables")


if __name__ == "__main__":
    main()
