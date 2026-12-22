"""Produce the official-aggrPCA production outputs (warped markers + cc).

Loads the scores exported by 09_aggpca_official.R (official
guidedPLS::aggrPCA v1.3.1, shared categories only) and applies the same
transfer used throughout the aggPCA family: RAW scores (no column
standardisation — that belongs to the guided-PLS chain only), kd-tree
11-nearest-neighbour match of target scores to source scores, unweighted
mean of the 11 source marker values.

Writes
  reviewer_response/output/{ds}/aggpca_official/{warped_markers.txt,cc.csv,meta.json}
  reviewer_response/output/{ds}/aggpca_official_ls/{...}

Every per-pair correlation is cross-checked against the independently
computed verification values (condition C) in
reviewer_response/v1.3.1_check/cc_comparison.csv; the script fails if any
pair deviates by more than 1e-9.

Run:  python3 reviewer_response/scripts/10_aggpca_official_warp.py <ds>
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

DATASET = sys.argv[1]
ROOT = rep.ROOT
CACHE = ROOT / "reviewer_response" / "cache" / "aggpca_official"
K_NN = 11
MK = rep.MARKERS[DATASET]
NAME = {"unit": "aggpca_official", "ls": "aggpca_official_ls"}


def read_bin(tag, which):
    dim = (CACHE / f"{tag}_{which}.bin.dim").read_text().split()
    n, p = int(dim[0]), int(dim[1])
    a = np.fromfile(CACHE / f"{tag}_{which}.bin", dtype=np.float64)
    return a.reshape((n, p), order="F")          # R column-major


def main():
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(DATASET)
    i1 = [feat1.index(m) for m in MK["source"]]
    i2 = [feat2.index(m) for m in MK["target"]]

    ref = pd.read_csv(ROOT / "reviewer_response" / "v1.3.1_check" /
                      "cc_comparison.csv")

    for proj in ["unit", "ls"]:
        tag = f"{DATASET}_{proj}"
        s1 = read_bin(tag, "scoreX1")
        s2 = read_bin(tag, "scoreX2")
        meta_fit = pd.read_csv(CACHE / f"{tag}_meta.csv").iloc[0].to_dict()
        assert s1.shape[0] == X1.shape[0] and s2.shape[0] == X2.shape[0]
        assert s1.shape[1] == s2.shape[1] == int(meta_fit["k"])

        nn = NearestNeighbors(n_neighbors=K_NN, algorithm="kd_tree").fit(s1)
        _, idx = nn.kneighbors(s2)
        warped_mk = X1[:, i1][idx].mean(axis=1)   # n2 x n_markers, raw scores
        cc = np.empty((len(i1), len(i2)))
        for a in range(len(i1)):
            for b in range(len(i2)):
                cc[a, b] = np.corrcoef(warped_mk[:, a], X2[:, i2[b]])[0, 1]

        # cross-check against the verification run (condition C)
        method_ref = {"unit": "aggpca", "ls": "aggpca_ls"}[proj]
        sub = ref[(ref.dataset.astype(str) == DATASET)
                  & (ref.method == method_ref)].set_index(
                      ["source_marker", "target_marker"])
        maxdev = 0.0
        for a, s in enumerate(MK["source"]):
            for b, t in enumerate(MK["target"]):
                refv = float(sub.loc[(s, t), "cc_C"])
                maxdev = max(maxdev, abs(cc[a, b] - refv))
        print(f"[{DATASET} {proj}] mean cc {cc.mean():.6f} | "
              f"max dev vs verification C = {maxdev:.3g}")
        assert maxdev <= 1e-9, \
            f"{proj}: deviates from verified condition C by {maxdev}"

        outdir = (ROOT / "reviewer_response" / "output" / DATASET
                  / NAME[proj])
        outdir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(warped_mk, columns=MK["source"]).to_csv(
            outdir / "warped_markers.txt", index=False)
        with open(outdir / "cc.csv", "w") as fh:
            for a, s in enumerate(MK["source"]):
                vals = " ".join(repr(float(v)) for v in cc[a])
                fh.write(f'"{s}" {vals}\n')
        meta = {
            "created": time.strftime("%Y-%m-%d %H:%M:%S"),
            "script": "reviewer_response/scripts/10_aggpca_official_warp.py",
            "fit": {k: (str(v) if not isinstance(v, (int, float)) else v)
                    for k, v in meta_fit.items()},
            "transfer": f"raw scores, kd_tree {K_NN}-NN, unweighted mean",
            "n_components_used": int(meta_fit["k"]),
            "mean_cc": float(cc.mean()),
            "max_dev_vs_v131_verification": float(maxdev),
        }
        with open(outdir / "meta.json", "w") as fh:
            json.dump(meta, fh, indent=1)
        print(f"  wrote {outdir}")


if __name__ == "__main__":
    main()
