"""Replicate the R guidedPLS + kNNWarping pipeline in Python and validate
against the cached R outputs (output/251208/guidedpls/{warped.txt,cc.csv}).

This establishes a trusted Python re-implementation that the reviewer-response
variants (class-balanced C, metadata-only baseline) build on, without re-running
the R container pipeline.

Pipeline being replicated (guidedPLS 1.2.0 .initguidedPLS + guidedPLS,
called by src/guidedpls.R, then src/Functions.R::kNNWarping):
  X1r = row-standardise X1 (each spot across features);  X2r likewise
  Y1r = row-standardise Y1 (each spot across categories); Y2r likewise
  YX1 = Y1r^T X1r   (q x p1);  YX2 = Y2r^T X2r   (q x p2)
  YX1, YX2 column-standardised (per feature, across the q categories)
  M  = YX1^T YX2    (p1 x p2 cross-association matrix)
  M  = U S V^T      (SVD)
  scoreX1 = X1 U    (ORIGINAL X1; n1 x d),  scoreX2 = X2 V
  kNNWarping: scoreX1/2 column-standardised (R scale());
  for each target spot: k=11 nearest source spots in first r=18 score dims
  warped_exp[target] = unweighted mean of those 11 source expression rows
Note: category columns of YX enter M as class SUMS of row-standardised
signal, so categories with more spots contribute more to M (class-size
weighting) — this is quantified in 02_guidedpls_classbalanced.py.

Usage: python3 reviewer_response/scripts/00_replicate_guidedpls.py [dataset]
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.neighbors import NearestNeighbors

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "reviewer_response" / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

R_PARAM, K_PARAM = 18, 11

MARKERS = {
    "251208": {
        "source": [
            "HexCer.36.1.O2.1", "HexCer.36.2.O2", "HexCer.38.2.O2",
            "HexCer.40.0.O2", "HexCer.40.1.O2", "HexCer.40.2.O2",
            "HexCer.41.1.O2", "HexCer.42.1.O2", "HexCer.42.2.O2",
            "HexCer.44.2.O2",
            "SM.31.1.O2", "SM.34.1.O2", "SM.35.1.O2",
            "SM.36.1.O2", "SM.36.2.O2", "SM.38.1.O2",
            "SM.41.2.O2", "SM.42.1.O2", "SM.42.2.O2", "SM.42.3.O2"],
        "target": ["Mog", "Sox10"]},
    "kidney": {"source": ["FA.22.6"], "target": ["Slc27a2"]},
}


def r_make_names(names):
    """Replicate R read.csv header mangling: make.names() + make.unique()."""
    import re
    out, seen = [], {}
    for nm in names:
        nm2 = re.sub(r"[^A-Za-z0-9._]", ".", str(nm))
        if re.match(r"^[0-9]", nm2) or re.match(r"^\.[0-9]", nm2):
            nm2 = "X" + nm2
        if nm2 in seen:
            seen[nm2] += 1
            nm2u = f"{nm2}.{seen[nm2]}"
        else:
            seen[nm2] = 0
            nm2u = nm2
        out.append(nm2u)
    return out


def load_inputs(dataset):
    """Load X1/X2/Y1/Y2 (and coords) with an npz cache for speed."""
    cache_file = CACHE / f"{dataset}_inputs.npz"
    base = ROOT / "data" / dataset
    if cache_file.exists():
        z = np.load(cache_file, allow_pickle=True)
        return (z["X1"], z["X2"], z["Y1"], z["Y2"],
                list(z["feat1"]), list(z["feat2"]), list(z["cats"]),
                z["tx"], z["ty"])
    X1df = pd.read_csv(base / "source" / "all_exp.csv")
    X2df = pd.read_csv(base / "target" / "all_exp.csv")
    Y1df = pd.read_csv(base / "source" / "anatomy.csv")
    Y2df = pd.read_csv(base / "target" / "anatomy.csv")
    assert list(Y1df.columns) == list(Y2df.columns)
    tx = pd.read_csv(base / "target" / "x.csv", header=None).values.ravel()
    ty = pd.read_csv(base / "target" / "y.csv", header=None).values.ravel()
    X1 = X1df.values.astype(np.float64)
    X2 = X2df.values.astype(np.float64)
    Y1 = Y1df.values.astype(np.float64)
    Y2 = Y2df.values.astype(np.float64)
    feat1 = r_make_names(X1df.columns)
    feat2 = r_make_names(X2df.columns)
    np.savez_compressed(cache_file, X1=X1, X2=X2, Y1=Y1, Y2=Y2,
                        feat1=np.array(feat1), feat2=np.array(feat2),
                        cats=np.array(Y1df.columns), tx=tx, ty=ty)
    return X1, X2, Y1, Y2, feat1, feat2, list(Y1df.columns), tx, ty


def row_standardize(M):
    """R t(scale(t(M))): center+scale each row (ddof=1)."""
    mu = M.mean(axis=1, keepdims=True)
    sd = M.std(axis=1, ddof=1, keepdims=True)
    return (M - mu) / sd


def col_standardize(M):
    """R scale(M): center+scale each column (ddof=1)."""
    return (M - M.mean(axis=0)) / M.std(axis=0, ddof=1)


def guided_pls_scores(X1, X2, Y1, Y2, rank=None, class_balanced=False):
    """Replicates guidedPLS 1.2.0 (dense path). Returns scores, singular
    values, M, and the per-category YX matrices (pre-column-standardisation)
    for the contribution analysis.

    class_balanced=True divides each category row of YX by its class size
    (class means instead of class sums) before column standardisation —
    the equal-category-weight variant for the reviewer response."""
    X1r = row_standardize(X1)
    X2r = row_standardize(X2)
    Y1r = row_standardize(Y1)
    Y2r = row_standardize(Y2)
    YX1 = Y1r.T @ X1r          # q x p1
    YX2 = Y2r.T @ X2r          # q x p2
    if class_balanced:
        n1c = Y1.sum(axis=0)
        n2c = Y2.sum(axis=0)
        YX1 = YX1 / np.maximum(n1c, 1)[:, None]
        YX2 = YX2 / np.maximum(n2c, 1)[:, None]
    YX1s = col_standardize(YX1)
    YX2s = col_standardize(YX2)
    M = YX1s.T @ YX2s          # p1 x p2
    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    if rank is None:
        # replicate guidedPLS default k = .minDim(X1, X2, Y1, Y2):
        # the min over ALL dimensions of the four input matrices
        rank = min(X1.shape + X2.shape + Y1.shape + Y2.shape)
    U, S, Vt = U[:, :rank], S[:rank], Vt[:rank]
    scoreX1 = X1 @ U           # original X1, as in the R package
    scoreX2 = X2 @ Vt.T
    return scoreX1, scoreX2, S, M, YX1s, YX2s


def r_scale(M):
    """R scale(): column-wise (x - mean) / sd with ddof=1."""
    return (M - M.mean(axis=0)) / M.std(axis=0, ddof=1)


def knn_warp(scoreX1, scoreX2, X1, r, k, d=None):
    s1 = r_scale(scoreX1)
    s2 = r_scale(scoreX2)
    if d is not None:
        # same effective-rank cap as src/Functions.R::kNNWarping:
        # standardising a numerically-zero singular-value axis inflates
        # solver-dependent noise to unit variance
        if not np.isfinite(d[0]) or d[0] <= 0:
            raise ValueError("knn_warp: leading singular value is zero "
                             "or non-finite")
        r = min(r, int((np.asarray(d) / d[0] > 1e-8).sum()))
    r = min(r, s1.shape[1], s2.shape[1])
    nn = NearestNeighbors(n_neighbors=k, algorithm="kd_tree").fit(s1[:, :r])
    _, idx = nn.kneighbors(s2[:, :r])
    warped = X1[idx].mean(axis=1)          # n2 x p1
    return warped, idx


def cor_combination(warped, X2, feat1, feat2, src_markers, tgt_markers):
    i1 = [feat1.index(m) for m in src_markers]
    i2 = [feat2.index(m) for m in tgt_markers]
    W = warped[:, i1]
    T = X2[:, i2]
    Wz = (W - W.mean(0)) / W.std(0)
    Tz = (T - T.mean(0)) / T.std(0)
    cc = (Wz.T @ Tz) / W.shape[0]          # len(src) x len(tgt)
    return pd.DataFrame(cc, index=src_markers, columns=tgt_markers)


def main():
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = load_inputs(DATASET)
    print(f"X1 {X1.shape}  X2 {X2.shape}  Y1 {Y1.shape}  Y2 {Y2.shape}")

    scoreX1, scoreX2, S, M, _, _ = guided_pls_scores(X1, X2, Y1, Y2)
    warped, idx = knn_warp(scoreX1, scoreX2, X1, R_PARAM, K_PARAM, d=S)

    mk = MARKERS[DATASET]
    cc = cor_combination(warped, X2, feat1, feat2, mk["source"], mk["target"])
    print("Python replication CC (head):")
    print(cc.head())

    # --- validate against cached R outputs ---
    out_r = ROOT / "output" / DATASET / "guidedpls"
    cc_r = pd.read_csv(out_r / "cc.csv", header=None, sep=r"\s+", engine="python")
    cc_r.columns = ["marker"] + mk["target"]
    cc_r = cc_r.set_index("marker")
    diff = np.abs(cc.values - cc_r.values)
    print(f"max |CC_py - CC_R| = {diff.max():.4f}")

    warped_r = pd.read_csv(out_r / "warped.txt")
    # column-wise correlation between Python and R warped signals, markers only
    cols = mk["source"]
    corr = [np.corrcoef(warped[:, feat1.index(c)], warped_r[c].values)[0, 1]
            for c in cols]
    print(f"warped marker columns: min corr(py, R) = {min(corr):.4f}, "
          f"mean = {np.mean(corr):.4f}")

    np.savez_compressed(CACHE / f"{DATASET}_replication.npz",
                        warped_markers=warped[:, [feat1.index(c) for c in cols]],
                        marker_names=np.array(cols),
                        singvals=S, knn_idx=idx)
    cc.to_csv(ROOT / "reviewer_response" / "tables" /
              f"{DATASET}_cc_guidedpls_python_replication.csv")
    print("saved replication cache + cc table")


if __name__ == "__main__":
    main()
