"""Metadata-aggregated PCA baselines (reviewer-response policy update).

Faithful port of fit_aggpca() in guidedPLS-experiments-sim
src/revision/methods.R (same formulation and implementation choices):

  per modality m:
    A_m  = class means of X_m over the one-hot categories (K x p_m)
    mu_m = simple mean of the PRESENT category rows of A_m
    Ac_m = A_m - mu_m; rows of categories absent in modality m set to 0
    b_m  = ||Ac_m||_F  (block scaling: each modality's total variance -> 1)
  B = [Ac_1/b_1, Ac_2/b_2]  (K x (p1+p2)),  SVD  B = V S L^T
  split L into L_1 (p1 x k), L_2 (p2 x k); transform spots
  Xt_m = (X_m - mu_m)/b_m and project:
    aggpca    (proj="unit"): Z_m = Xt_m L_m diag(1/||l_mj||)
    aggpca_ls (proj="ls")  : Z_m = Xt_m L_m (L_m^T L_m)^{-1}
      -> category centroids of both modalities coincide exactly in V S.

Warping: identical to the guided-PLS pipeline's kNNWarping (k = 11 nearest
source spots per target spot in the first r latent dims, unweighted mean of
their expression) EXCEPT that the scores are used raw, without per-modality
column standardisation: the aggpca formulation already places both modalities
in one common coordinate system, and the sim benchmark evaluates these raw
scores directly (src/revision/evaluate_revision.R). r = min(18, K-1):
centring across categories leaves at most K-1 informative components
(sim summary: components beyond K-1 are indeterminate and harmful).

Outputs: reviewer_response/output/{ds}/{aggpca,aggpca_ls}/{warped.txt,cc.csv}

Usage: python3 reviewer_response/scripts/06_aggpca.py [dataset]
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = rep.ROOT
OUTBASE = ROOT / "reviewer_response" / "output" / DATASET


def aggpca_scores(X1, X2, Y1, Y2, proj="unit", r=18):
    def prep(X, Y):
        nk = Y.sum(axis=0)
        A = (Y.T @ X) / np.maximum(nk, 1)[:, None]      # K x p class means
        present = nk > 0
        mu = A[present].mean(axis=0)
        Ac = A - mu
        Ac[~present] = 0.0                              # empty categories: no say
        b = np.sqrt((Ac ** 2).sum())
        return Ac / b, mu, b
    B1, mu1, b1 = prep(X1, Y1)
    B2, mu2, b2 = prep(X2, Y2)
    K = B1.shape[0]
    r = min(r, K - 1)
    _, S, Lt = np.linalg.svd(np.concatenate([B1, B2], axis=1),
                             full_matrices=False)
    L = Lt.T
    p1 = X1.shape[1]
    L1, L2 = L[:p1, :r], L[p1:, :r]
    Xt1 = (X1 - mu1) / b1
    Xt2 = (X2 - mu2) / b2
    if proj == "unit":
        Z1 = Xt1 @ (L1 / np.linalg.norm(L1, axis=0))
        Z2 = Xt2 @ (L2 / np.linalg.norm(L2, axis=0))
    else:                                               # least-squares
        Z1 = Xt1 @ L1 @ np.linalg.inv(L1.T @ L1)
        Z2 = Xt2 @ L2 @ np.linalg.inv(L2.T @ L2)
    return Z1, Z2, S, r


def main():
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(DATASET)
    mk = rep.MARKERS[DATASET]
    for name, proj in [("aggpca", "unit"), ("aggpca_ls", "ls")]:
        Z1, Z2, S, r = aggpca_scores(X1, X2, Y1, Y2, proj=proj,
                                     r=rep.R_PARAM)
        # kNN warping on RAW common-coordinate scores (no standardisation)
        nn = NearestNeighbors(n_neighbors=rep.K_PARAM,
                              algorithm="kd_tree").fit(Z1)
        _, idx = nn.kneighbors(Z2)
        warped = X1[idx].mean(axis=1)
        cc = rep.cor_combination(warped, X2, feat1, feat2,
                                 mk["source"], mk["target"])
        outdir = OUTBASE / name
        outdir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(warped, columns=feat1).to_csv(outdir / "warped.txt",
                                                   index=False)
        with open(outdir / "cc.csv", "w") as fh:
            for s in mk["source"]:
                vals = " ".join(repr(float(cc.loc[s, t]))
                                for t in mk["target"])
                fh.write(f'"{s}" {vals}\n')
        print(f"[{name}] r={r} comps, mean CC = {cc.values.mean():.4f} "
              f"(min {cc.values.min():.3f}, max {cc.values.max():.3f})")


if __name__ == "__main__":
    main()
