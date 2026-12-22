"""Spatial block bootstrap for marker-pair Pearson correlations
(reviewer request: are the CC differences in Fig 3B meaningful, given that
spots are not independent because of spatial autocorrelation?).

Design
------
Target spots are partitioned into contiguous square blocks on the ST
coordinate grid. A bootstrap replicate resamples BLOCKS with replacement
(not spots), preserving short-range spatial dependence within blocks; the
same resampled blocks are applied to every method, so method differences
are paired. Correlations are recomputed from block-level sufficient
statistics (sums / sums of squares / cross-products are additive over
blocks), which makes the resampling exact and fast.

We deliberately do NOT report naive spot-level Pearson p-values: with
n = 39,891 pseudo-replicated spots they are meaninglessly small.

Outputs (reviewer_response/tables/):
  {ds}_bootstrap_method_ci.csv   per-method mean-over-40-pairs CC with 95% CI,
                                 for each block grid size
  {ds}_bootstrap_diff_ci.csv     paired differences in mean CC
                                 (guidedpls - every other method; and
                                 guidedpls variants vs metadata baseline),
                                 95% percentile CI (no p-values: the ordinary
                                 bootstrap distribution is centred on the
                                 observed difference, not on a null, so sign
                                 proportions from it are not null p-values)
  {ds}_bootstrap_pair_ci_guidedpls.csv  per-pair 95% CI for guided-PLS and the
                                 metadata baseline (main grid size)

Usage: python3 reviewer_response/scripts/04_spatial_block_bootstrap.py [dataset]
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

DATASET = sys.argv[1] if len(sys.argv) > 1 else "251208"
ROOT = rep.ROOT
TABLES = ROOT / "reviewer_response" / "tables"
RNG = np.random.default_rng(20261208)
B = 2000                      # bootstrap replicates
GRID_SIZES = [6, 10, 14]      # g x g candidate block grids; 10 is the main one
MAIN_GRID = 10

MK = rep.MARKERS[DATASET]
SRC, TGT = MK["source"], MK["target"]


def warped_or_markers(d):
    """Full warped.txt, or the marker-columns-only file it was trimmed to
    (large kidney matrices are trimmed to save disk; both are CSV with the
    same header style, and only the marker columns are read anyway)."""
    full = d / "warped.txt"
    return full if full.exists() else d / "warped_markers.txt"


def method_paths(best):
    base = ROOT / "output" / DATASET
    nb = ROOT / "reviewer_response" / "output" / DATASET
    paths = {
        "ir_sum_rigid": base / "ir_sum_rigid/warped.txt",
        "ir_sum_affine": base / "ir_sum_affine/warped.txt",
        "ir_sum_sitk_rigid": base / "ir_sum_sitk_rigid/warped.txt",
        "ir_anat_rigid": base / "ir_anat_rigid/warped.txt",
        "ir_anat_affine": base / "ir_anat_affine/warped.txt",
        "ir_anat_sitk_rigid": base / "ir_anat_sitk_rigid/warped.txt",
        # qGW: row-order-corrected output (08_qgw_verify_fix.py); the
        # pre-fix warped.txt under output/ has misaligned rows
        f"qgw ({best['qgw']})":
            nb / f"qgw_fixed/{best['qgw']}/warped_markers.txt",
        f"frlc ({best['frlc']})": base / f"frlc/{best['frlc']}/warped.txt",
        f"lrgw ({best['lrgw']})": base / f"lrgw/{best['lrgw']}/warped.txt",
        # kidney guided-PLS: effective-rank rule (3 informative components);
        # brain is unchanged (effective rank 118 >= 18)
        "guidedpls": (nb / "guidedpls_effrank/warped_markers.txt"
                      if DATASET == "kidney"
                      else base / "guidedpls/warped.txt"),
        "metadata_baseline": warped_or_markers(nb / "metadata_baseline"),
        "guidedpls_classbalanced": warped_or_markers(
            nb / "guidedpls_classbalanced"),
        "guidedpls_coarse": warped_or_markers(nb / "guidedpls_coarse"),
        "aggpca": warped_or_markers(nb / "aggpca"),
        "aggpca_ls": warped_or_markers(nb / "aggpca_ls"),
        "aggpca_official": warped_or_markers(nb / "aggpca_official"),
        "aggpca_official_ls": warped_or_markers(nb / "aggpca_official_ls"),
    }
    missing = [m for m, p in paths.items() if not p.exists()]
    for m in missing:
        print(f"note: {m} has no warped file ({paths[m]}); excluded "
              "(kidney lrgw is the known degenerate case)")
    return {m: p for m, p in paths.items() if p.exists()}


def read_marker_cols(path):
    """Read only the 20 source-marker columns, tolerating raw or R-mangled
    column headers."""
    hdr = pd.read_csv(path, nrows=0)
    cols = list(hdr.columns)
    rcols = rep.r_make_names(cols)
    name_map = dict(zip(rcols, cols))
    use = [name_map[m] for m in SRC]
    df = pd.read_csv(path, usecols=use)[use]
    return df.values.astype(np.float64)


def corr_from_stats(n, Sx, Sx2, Sy, Sy2, Sxy):
    cov = Sxy - Sx * Sy / n
    vx = Sx2 - Sx ** 2 / n
    vy = Sy2 - Sy ** 2 / n
    denom = np.sqrt(np.maximum(vx, 0) * np.maximum(vy, 0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denom > 0, cov / denom, np.nan)


def block_ids(tx, ty, g):
    """Assign each target spot to a cell of a g x g grid over the bbox."""
    bx = np.clip(((tx - tx.min()) / (tx.max() - tx.min() + 1e-12) * g)
                 .astype(int), 0, g - 1)
    by = np.clip(((ty - ty.min()) / (ty.max() - ty.min() + 1e-12) * g)
                 .astype(int), 0, g - 1)
    raw = bx * g + by
    uniq, ids = np.unique(raw, return_inverse=True)
    return ids, len(uniq)


def bootstrap_cc(A, T, ids, nblocks, B):
    """A: n x K warped-marker matrix (all methods concatenated);
    T: n x ntgt. Returns cc_boot: B x K x ntgt."""
    n, K = A.shape
    cnt = np.bincount(ids, minlength=nblocks).astype(np.float64)
    SA = np.zeros((nblocks, K)); SA2 = np.zeros((nblocks, K))
    ST = np.zeros((nblocks, T.shape[1])); ST2 = np.zeros_like(ST)
    np.add.at(SA, ids, A); np.add.at(SA2, ids, A ** 2)
    np.add.at(ST, ids, T); np.add.at(ST2, ids, T ** 2)
    SAT = []
    for j in range(T.shape[1]):
        S = np.zeros((nblocks, K))
        np.add.at(S, ids, A * T[:, [j]])
        SAT.append(S)
    # multinomial block counts, B replicates x nblocks
    W = RNG.multinomial(nblocks, np.full(nblocks, 1 / nblocks), size=B
                        ).astype(np.float64)
    n_rep = W @ cnt                              # B
    SA_r = W @ SA; SA2_r = W @ SA2               # B x K
    ST_r = W @ ST; ST2_r = W @ ST2               # B x ntgt
    out = np.empty((B, K, T.shape[1]))
    for j in range(T.shape[1]):
        SAT_r = W @ SAT[j]                       # B x K
        out[:, :, j] = corr_from_stats(
            n_rep[:, None], SA_r, SA2_r,
            ST_r[:, [j]], ST2_r[:, [j]], SAT_r)
    return out


def pctl(x, qs=(2.5, 50, 97.5)):
    return np.nanpercentile(x, qs, axis=0)


def main():
    best = dict(line.split("\t") for line in
                (TABLES / f"{DATASET}_best_ot_params.txt")
                .read_text().strip().split("\n"))
    paths = method_paths(best)
    methods = list(paths)

    _, X2, _, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(DATASET)
    i2 = [feat2.index(m) for m in TGT]
    T = X2[:, i2]

    print("loading warped markers for", len(methods), "methods ...")
    mats, kept = [], []
    for m in methods:
        try:
            mat = read_marker_cols(paths[m])
            if mat.shape[0] != T.shape[0]:
                raise ValueError(f"{mat.shape[0]} rows != {T.shape[0]}")
            mats.append(mat)
            kept.append(m)
        except Exception as e:                      # degenerate output
            print(f"skipping {m}: unusable warped.txt ({e})")
    methods = kept
    A = np.concatenate(mats, axis=1)

    nS = len(SRC)
    meth_rows, diff_rows, pair_rows = [], [], []
    for g in GRID_SIZES:
        ids, nblocks = block_ids(tx, ty, g)
        bsz = np.bincount(ids)
        print(f"grid {g}x{g}: {nblocks} occupied blocks, "
              f"median {int(np.median(bsz))} spots/block")
        cc = bootstrap_cc(A, T, ids, nblocks, B)        # B x (13*20) x 2
        cc = cc.reshape(B, len(methods), nS, len(TGT))  # B x m x s x t
        mean_cc = np.nanmean(cc.reshape(B, len(methods), -1), axis=2)  # B x m

        for mi, m in enumerate(methods):
            lo, med, hi = pctl(mean_cc[:, mi])
            meth_rows.append({"grid": f"{g}x{g}", "n_blocks": nblocks,
                              "method": m, "mean_cc_ci_lo": lo,
                              "mean_cc_median": med, "mean_cc_ci_hi": hi})

        comps = ([("guidedpls", m) for m in methods if m != "guidedpls"]
                 + [(a, b) for a, b in
                    [("guidedpls_classbalanced", "metadata_baseline"),
                     ("guidedpls_coarse", "metadata_baseline"),
                     ("aggpca", "metadata_baseline"),
                     ("aggpca_ls", "metadata_baseline"),
                     ("aggpca_official", "metadata_baseline"),
                     ("aggpca_official_ls", "metadata_baseline"),
                     ("aggpca_official", "aggpca_official_ls")]
                    if a in methods and b in methods])
        for a, b in comps:
            d = mean_cc[:, methods.index(a)] - mean_cc[:, methods.index(b)]
            ok = ~np.isnan(d)
            if ok.sum() < B // 2:      # degenerate method: CI undefined
                lo = med = hi = np.nan
            else:
                lo, med, hi = pctl(d[ok])
            diff_rows.append({"grid": f"{g}x{g}",
                              "comparison": f"{a} - {b}",
                              "diff_ci_lo": lo, "diff_median": med,
                              "diff_ci_hi": hi})

        if g == MAIN_GRID:
            for m in ["guidedpls", "metadata_baseline",
                      "guidedpls_classbalanced", "aggpca", "aggpca_ls",
                      "aggpca_official", "aggpca_official_ls"]:
                if m not in methods:
                    continue
                mi = methods.index(m)
                for si, s in enumerate(SRC):
                    for ti, t in enumerate(TGT):
                        lo, med, hi = pctl(cc[:, mi, si, ti])
                        pair_rows.append({
                            "method": m, "source_marker": s,
                            "target_marker": t, "cc_ci_lo": lo,
                            "cc_median": med, "cc_ci_hi": hi})

    pd.DataFrame(meth_rows).to_csv(
        TABLES / f"{DATASET}_bootstrap_method_ci.csv", index=False)
    pd.DataFrame(diff_rows).to_csv(
        TABLES / f"{DATASET}_bootstrap_diff_ci.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(
        TABLES / f"{DATASET}_bootstrap_pair_ci_guidedpls.csv", index=False)
    print("wrote bootstrap CI tables "
          f"(B={B}, grids {GRID_SIZES}, seed 20261208)")

    main_df = pd.DataFrame(meth_rows)
    print(main_df[main_df.grid == f"{MAIN_GRID}x{MAIN_GRID}"]
          .sort_values("mean_cc_median", ascending=False).round(3)
          .to_string(index=False))


if __name__ == "__main__":
    main()
