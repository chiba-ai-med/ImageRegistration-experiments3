"""Input consistency check for the v1.3.1 reproducibility study.

Records, for data/{ds}/{source,target}/{all_exp,anatomy}.csv:
  - SHA256, file size
  - parsed matrix dimensions (proper CSV parsing; raw comma counts are wrong
    because CCF region names and lipid names contain quoted commas)
  - header names after R read.csv mangling (make.names + make.unique)
and verifies the reviewer_response/cache/{ds}_inputs.npz cache matches the
CSVs exactly (dims, names, categories, full array equality).

Output: reviewer_response/v1.3.1_check/inputs_check.csv
"""
import hashlib
import sys
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reviewer_response" / "scripts"))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

OUT = ROOT / "reviewer_response" / "v1.3.1_check"
rows = []

for ds in ["251208", "kidney"]:
    base = ROOT / "data" / ds
    csvs = {"X1": base / "source" / "all_exp.csv",
            "X2": base / "target" / "all_exp.csv",
            "Y1": base / "source" / "anatomy.csv",
            "Y2": base / "target" / "anatomy.csv"}
    parsed = {}
    for key, f in csvs.items():
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 22), b""):
                h.update(chunk)
        df = pd.read_csv(f)
        parsed[key] = df
        rows.append({"dataset": ds, "matrix": key, "file": str(f.relative_to(ROOT)),
                     "sha256": h.hexdigest(), "n_rows": df.shape[0],
                     "n_cols": df.shape[1]})
    X1, X2, Y1, Y2, feat1, feat2, cats, tx, ty = rep.load_inputs(ds)
    checks = {
        "dims": (X1.shape == parsed["X1"].shape and X2.shape == parsed["X2"].shape
                 and Y1.shape == parsed["Y1"].shape and Y2.shape == parsed["Y2"].shape),
        "feat1_names": feat1 == rep.r_make_names(parsed["X1"].columns),
        "feat2_names": feat2 == rep.r_make_names(parsed["X2"].columns),
        "cats_names": list(cats) == list(parsed["Y1"].columns),
        "cats_order_match_Y2": list(parsed["Y1"].columns) == list(parsed["Y2"].columns),
        "X1_equal": np.array_equal(X1, parsed["X1"].values.astype(np.float64)),
        "X2_equal": np.array_equal(X2, parsed["X2"].values.astype(np.float64)),
        "Y1_equal": np.array_equal(Y1, parsed["Y1"].values.astype(np.float64)),
        "Y2_equal": np.array_equal(Y2, parsed["Y2"].values.astype(np.float64)),
    }
    for k, v in checks.items():
        rows.append({"dataset": ds, "matrix": "cache_vs_csv", "file": k,
                     "sha256": "", "n_rows": "", "n_cols": "",
                     "ok": bool(v)})
    print(ds, {k: bool(v) for k, v in checks.items()})
    print(ds, "dims:", X1.shape, X2.shape, Y1.shape, Y2.shape,
          "categories:", len(cats))

pd.DataFrame(rows).to_csv(OUT / "inputs_check.csv", index=False)
print("wrote", OUT / "inputs_check.csv")
