"""Metadata-only baseline (reviewer request: trivial label-only baseline).

For each anatomy category c, compute the mean source expression over all
source spots labelled c, and assign that constant vector to every TARGET spot
labelled c. No latent structure is used — within a category the predicted
signal is constant; spatial variation in the prediction comes only from the
anatomical label map itself.

Categories with target spots but zero source spots fall back to the global
source mean (count reported). Output format matches output/{ds}/{m}/:
  reviewer_response/output/{ds}/metadata_baseline/warped.txt  (n2 x p1 csv)
  reviewer_response/output/{ds}/metadata_baseline/cc.csv      (same as evaluate.R)

Usage: python3 reviewer_response/scripts/01_metadata_baseline.py [dataset]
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
OUT = ROOT / "reviewer_response" / "output" / DATASET / "metadata_baseline"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(DATASET)
    n1c = Y1.sum(axis=0)                     # source spots per category
    n2c = Y2.sum(axis=0)                     # target spots per category

    # class means of source expression; empty source classes -> global mean
    sums = Y1.T @ X1                         # q x p1
    global_mean = X1.mean(axis=0)
    means = np.where(n1c[:, None] > 0, sums / np.maximum(n1c, 1)[:, None],
                     global_mean[None, :])
    empty_src = (n1c == 0) & (n2c > 0)
    print(f"categories: {len(cats)}; target-only categories falling back to "
          f"global source mean: {int(empty_src.sum())} "
          f"({int(Y2[:, empty_src].sum())} target spots)")

    # assign per-category mean to each target spot via its one-hot row
    warped = Y2 @ means                      # n2 x p1
    # spots with no label at all (should not exist) -> global mean
    unlabeled = Y2.sum(axis=1) == 0
    if unlabeled.any():
        warped[unlabeled] = global_mean
        print(f"unlabeled target spots: {int(unlabeled.sum())}")

    mk = rep.MARKERS[DATASET]
    cc = rep.cor_combination(warped, X2, feat1, feat2,
                             mk["source"], mk["target"])
    print("metadata-only baseline CC:")
    print(cc.describe().loc[["mean", "min", "max"]])

    pd.DataFrame(warped, columns=feat1).to_csv(OUT / "warped.txt", index=False)
    # cc.csv in the same whitespace format as evaluate.R output
    with open(OUT / "cc.csv", "w") as fh:
        for s in mk["source"]:
            vals = " ".join(repr(float(cc.loc[s, t])) for t in mk["target"])
            fh.write(f'"{s}" {vals}\n')
    print(f"wrote {OUT}/warped.txt and cc.csv")


if __name__ == "__main__":
    main()
