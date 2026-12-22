"""aggrPCA three-way comparison (toy + real data).

A: existing 06_aggpca.py formulation on the UNION one-hot Y (194 union
   categories for brain; one-sided categories are zeroed after centring on
   the present rows). This is what the stored reviewer_response results use.
B: the same Python function on Y restricted to categories non-empty in BOTH
   datasets (brain: 117 shared; kidney: all 4 = identical to A).
C: official guidedPLS 1.3.1 aggrPCA() (R, scripts/06_aggrpca_real.R exports).

A->B isolates the category handling; B->C the implementation (same
formulation); A->C the full replacement. kNN (sklearn kd_tree, k=11, raw
double-precision scores — identical NN implementation for A/B/C) -> warped
markers -> per-pair CC.

Usage: python3 07_aggrpca_compare.py   (run from the repo root)
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.neighbors import NearestNeighbors

ROOT = Path.cwd()
assert (ROOT / "CLAUDE.md").exists()
SCR = ROOT / "reviewer_response" / "scripts"
WORK = ROOT / "reviewer_response" / "v1.3.1_check" / "work"
sys.path.insert(0, str(SCR))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")
agg = import_module("06_aggpca")

rows, cc_rows, nb_rows = [], [], []


def cmp_row(dataset, comparison, stage, old, new):
    old = np.asarray(old, float).ravel()
    new = np.asarray(new, float).ravel()
    fin = np.isfinite(old) & np.isfinite(new)
    d = np.abs(new[fin] - old[fin])
    tol = 1e-10 + 1e-8 * np.abs(old[fin])
    verdict = ("未検証" if not fin.any() else
               "完全一致" if d.max() == 0 else
               "許容誤差内" if (d <= tol).all() else "差あり")
    rows.append(dict(dataset=dataset, comparison=comparison, stage=stage,
        n=old.size, n_nonfinite=int((~fin).sum()),
        max_abs_diff=float(d.max()) if fin.any() else np.nan,
        max_rel_diff=float((d / np.maximum(np.abs(old[fin]), 2.3e-16)).max())
            if fin.any() else np.nan,
        n_outside_tol=int((d > tol).sum()), verdict=verdict))


def read_bin(tag, name):
    p = WORK / f"{tag}_{name}.bin"
    nr, nc = map(int, (WORK / f"{tag}_{name}.bin.dim").read_text().split())
    return np.fromfile(p, dtype=np.float64).reshape((nr, nc), order="F")


def align(ref, other):
    """Joint per-component sign alignment using score column dot products."""
    s = np.sign((ref * other[:, :ref.shape[1]]).sum(axis=0))
    s[s == 0] = 1
    return s


def prep_stage(X, Y):
    """Stage artifacts of the Python aggpca aggregation (same code as
    06_aggpca.aggpca_scores.prep)."""
    nk = Y.sum(axis=0)
    A = (Y.T @ X) / np.maximum(nk, 1)[:, None]
    present = nk > 0
    mu = A[present].mean(axis=0)
    Ac = A - mu
    Ac[~present] = 0.0
    b = np.sqrt((Ac ** 2).sum())
    return Ac / b, mu, b


def knn_cc(Z1, Z2, X1, feat1, X2, feat2, mk):
    nn = NearestNeighbors(n_neighbors=rep.K_PARAM, algorithm="kd_tree").fit(Z1)
    _, idx = nn.kneighbors(Z2)
    i1 = [feat1.index(m) for m in mk["source"]]
    warped = X1[:, i1][idx].mean(axis=1)
    cc = np.full((len(mk["source"]), len(mk["target"])), np.nan)
    i2 = [feat2.index(m) for m in mk["target"]]
    for a in range(len(i1)):
        for b_ in range(len(i2)):
            cc[a, b_] = np.corrcoef(warped[:, a], X2[:, i2[b_]])[0, 1]
    return idx, warped, cc


def frac_changed(ia, ib):
    sa = np.sort(ia, axis=1); sb = np.sort(ib, axis=1)
    ch = (sa != sb).any(axis=1)
    return int(ch.sum()), float(ch.mean())


# ---------------- toy ----------------
tX1 = pd.read_csv(WORK / "toy_X1.csv").values
tX2 = pd.read_csv(WORK / "toy_X2.csv").values
tY1 = pd.read_csv(WORK / "toy_Y1.csv").values
tY2 = pd.read_csv(WORK / "toy_Y2.csv").values
shared = (tY1.sum(0) > 0) & (tY2.sum(0) > 0)
for pr in ["unit", "ls"]:
    ZA1, ZA2, SA, rA = agg.aggpca_scores(tX1, tX2, tY1, tY2, proj=pr, r=3)
    ZB1, ZB2, SB, rB = agg.aggpca_scores(tX1, tX2, tY1[:, shared],
                                         tY2[:, shared], proj=pr, r=3)
    ZC1 = pd.read_csv(WORK / f"toy_aggr_{pr}_k3_scoreX1.csv").values
    ZC2 = pd.read_csv(WORK / f"toy_aggr_{pr}_k3_scoreX2.csv").values
    s = align(ZB1, ZC1)
    cmp_row("toy", f"aggr_{pr}_B_vs_C", "scoreX1 (sign-aligned)", ZB1, ZC1 * s)
    cmp_row("toy", f"aggr_{pr}_B_vs_C", "scoreX2 (sign-aligned)", ZB2, ZC2 * s)
    sa = align(ZA1, ZC1)
    cmp_row("toy", f"aggr_{pr}_A_vs_C", "scoreX1 (sign-aligned)", ZA1, ZC1 * sa)

# ---------------- real ----------------
for ds in ["251208", "kidney"]:
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(ds)
    mk = rep.MARKERS[ds]
    r = 18 if ds == "251208" else 3
    shared = (Y1.sum(0) > 0) & (Y2.sum(0) > 0)
    only1 = int(((Y1.sum(0) > 0) & ~(Y2.sum(0) > 0)).sum())
    only2 = int((~(Y1.sum(0) > 0) & (Y2.sum(0) > 0)).sum())
    print(f"[{ds}] union={len(cats)} shared={int(shared.sum())} "
          f"source-only={only1} target-only={only2}")

    for pr, name in [("unit", "aggpca"), ("ls", "aggpca_ls")]:
        tag = f"{ds}_aggr_{pr}"
        meta = pd.read_csv(WORK / f"{tag}_meta.csv")
        cat_tab = pd.read_csv(WORK / f"{tag}_categories.csv")
        assert int(meta["k"].iloc[0]) == r, "official aggrPCA changed k"
        assert int(cat_tab["used"].sum()) == int(shared.sum())

        # A (union formulation, as stored)
        ZA1, ZA2, SA, rA = agg.aggpca_scores(X1, X2, Y1, Y2, proj=pr,
                                             r=rep.R_PARAM)
        # B (shared categories only, same Python code)
        ZB1, ZB2, SB, rB = agg.aggpca_scores(X1, X2, Y1[:, shared],
                                             Y2[:, shared], proj=pr,
                                             r=rep.R_PARAM)
        # C (official aggrPCA, R)
        ZC1 = read_bin(tag, "scoreX1"); ZC2 = read_bin(tag, "scoreX2")

        # stage comparison for B vs C (same formulation)
        B1s, mu1B, b1B = prep_stage(X1, Y1[:, shared])
        mu1C = pd.read_csv(WORK / f"{tag}_mu1.csv")["mu1"].values
        dC = np.loadtxt(WORK / f"{tag}_d.txt")
        cmp_row(ds, f"aggr_{pr}_B_vs_C", "mu1 (feature means)", mu1B, mu1C)
        cmp_row(ds, f"aggr_{pr}_B_vs_C", "b1 (block norm)",
                [b1B], [float(meta["b1"].iloc[0])])
        nd = min(len(SB), int(meta["rank"].iloc[0]))
        cmp_row(ds, f"aggr_{pr}_B_vs_C", "singular values (to rank)",
                SB[:nd], dC[:nd])
        sBC = align(ZB1, ZC1)
        cmp_row(ds, f"aggr_{pr}_B_vs_C", "scoreX1 (sign-aligned)", ZB1, ZC1 * sBC)
        cmp_row(ds, f"aggr_{pr}_B_vs_C", "scoreX2 (sign-aligned)", ZB2, ZC2 * sBC)
        sAB = align(ZA1, ZB1)
        cmp_row(ds, f"aggr_{pr}_A_vs_B", "scoreX1 (sign-aligned)", ZA1, ZB1 * sAB)
        sAC = align(ZA1, ZC1)
        cmp_row(ds, f"aggr_{pr}_A_vs_C", "scoreX1 (sign-aligned)", ZA1, ZC1 * sAC)

        # chains
        chains = {}
        for cond, (z1, z2) in [("A", (ZA1, ZA2)), ("B", (ZB1, ZB2)),
                               ("C", (ZC1, ZC2))]:
            idx, warped, cc = knn_cc(z1, z2, X1, feat1, X2, feat2, mk)
            chains[cond] = (idx, warped, cc)
            for a, sm in enumerate(mk["source"]):
                for b_, tm in enumerate(mk["target"]):
                    cc_rows.append(dict(dataset=ds, method=name,
                        condition=cond, source_marker=sm, target_marker=tm,
                        cc=cc[a, b_]))
        # A must reproduce the stored cc.csv
        stored = pd.read_csv(ROOT / "reviewer_response" / "output" / ds /
                             name / "cc.csv", header=None, sep=r"\s+",
                             engine="python").set_index(0)
        cmp_row(ds, f"aggr_{pr}_A_vs_stored", "CC per pair (stored cc.csv)",
                stored.values, chains["A"][2])
        for pa, pb in [("A", "B"), ("B", "C"), ("A", "C")]:
            n_ch, fr = frac_changed(chains[pa][0], chains[pb][0])
            nb_rows.append(dict(dataset=ds, method=name,
                comparison=f"{pa}_vs_{pb}", n_spots=len(chains[pa][0]),
                n_changed=n_ch, frac_changed=fr))
            cmp_row(ds, f"aggr_{pr}_{pa}_vs_{pb}", "warped markers",
                    chains[pa][1], chains[pb][1])
            cmp_row(ds, f"aggr_{pr}_{pa}_vs_{pb}", "CC per pair",
                    chains[pa][2], chains[pb][2])
        print(f"[{ds} {name}] meanCC A={chains['A'][2].mean():.6f} "
              f"B={chains['B'][2].mean():.6f} C={chains['C'][2].mean():.6f} "
              f"warnings: {meta['warnings'].iloc[0]!r}")

pd.DataFrame(rows).to_csv(WORK / "aggr_checks.csv", index=False)
pd.DataFrame(cc_rows).to_csv(WORK / "aggr_cc.csv", index=False)
pd.DataFrame(nb_rows).to_csv(WORK / "aggr_neighbours.csv", index=False)
print("wrote aggr_checks / aggr_cc / aggr_neighbours")
