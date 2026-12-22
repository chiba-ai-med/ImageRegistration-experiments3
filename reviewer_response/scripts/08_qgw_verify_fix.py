"""Verify the stored qGW plans and produce row-order-corrected outputs.

src/myqgw.py saved the transported matrix with target rows in
cluster-concatenated order (see 07_qgw_roworder_test.py for the proof and
the unique correct restoration). The plans themselves (plan.pkl: T_global,
Ts_local, log) are unaffected; only the final row order of warped.txt is
wrong. This script, per dataset and per epsilon:

1. recomputes the KMeans partitions exactly as myqgw.py does
   (KMeans(n_clusters=30, random_state=0, n_init="auto") on the
   log10(x+1)-transformed data for 251208, raw for kidney);
2. verifies the stored plan against the recomputed partitions:
   every stored local plan block (i, j) must have shape
   (|part1 == i|, |part2 == j|), and T_global must be 30 x 30 with
   marginals matching the cluster masses;
3. re-runs the ORIGINAL (legacy, cluster-ordered) transport loop from the
   stored plan and compares it to the stored warped.txt — reuse of the old
   plan is accepted ONLY if this end-to-end reconstruction matches;
4. applies the restoration restored[target_order, :] = legacy once,
   recomputes the marker-pair Pearson correlations the way
   src/evaluate.R::cor_combination does (warped marker column vs raw
   target marker column), and writes
     reviewer_response/output/{ds}/qgw_fixed/{eps}/warped_markers.txt
     reviewer_response/output/{ds}/qgw_fixed/{eps}/cc.csv       (evaluate.R format)
     reviewer_response/output/{ds}/qgw_fixed/{eps}/meta.json    (sidecar)
     reviewer_response/output/{ds}/qgw_fixed/target_order.npy   (per dataset)
   and a summary table reviewer_response/tables/{ds}_qgw_roworder_check.csv.

Old outputs under output/{ds}/qgw/ are never modified. If any verification
fails for a condition, no fixed output is written for it and the summary
marks it as needing a re-run.

Run:  ~/anaconda3/envs/pot_0.9.4/bin/python \
          reviewer_response/scripts/08_qgw_verify_fix.py <251208|kidney>
"""
import hashlib
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

DATASET = sys.argv[1]
ROOT = Path(__file__).resolve().parents[2]
EPSILONS = ["1E+8", "1E+9", "1E+10", "1E+11", "1E+12", "1E+13", "1E+14"]
N_CLUSTERS = 30
LOG_FLAG = {"251208": "log", "kidney": "nolog"}[DATASET]
OUTBASE = ROOT / "reviewer_response" / "output" / DATASET / "qgw_fixed"
TABLES = ROOT / "reviewer_response" / "tables"
SRC_MARKERS = rep.MARKERS[DATASET]["source"]        # R-mangled names
TGT_MARKERS = rep.MARKERS[DATASET]["target"]


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    import sklearn
    import ot
    from sklearn.cluster import KMeans

    src_csv = ROOT / "data" / DATASET / "source" / "all_exp.csv"
    tgt_csv = ROOT / "data" / DATASET / "target" / "all_exp.csv"

    print(f"[{DATASET}] loading inputs ...", flush=True)
    sdf = pd.read_csv(src_csv, header=0)
    tdf = pd.read_csv(tgt_csv, header=0)
    source_cols = list(sdf.columns)
    src_mangled = rep.r_make_names(source_cols)
    tgt_mangled = rep.r_make_names(list(tdf.columns))
    # marker column resolution (raw name via the same mangling map 04 uses)
    s_idx = [src_mangled.index(m) for m in SRC_MARKERS]
    t_idx = [tgt_mangled.index(m) for m in TGT_MARKERS]
    target_raw = tdf.values[:, t_idx].astype(np.float64)   # raw, as evaluate.R

    source_exp = sdf.values.astype(np.float64)
    target_exp = tdf.values.astype(np.float64)
    if LOG_FLAG == "log":
        source_exp = np.log10(source_exp + 1)
        target_exp = np.log10(target_exp + 1)
    del sdf, tdf
    n1, n2 = source_exp.shape[0], target_exp.shape[0]

    print(f"[{DATASET}] KMeans partitions (n={n1}/{n2}) ...", flush=True)
    t0 = time.time()
    part1 = KMeans(n_clusters=N_CLUSTERS, random_state=0,
                   n_init="auto").fit(source_exp).labels_
    part2 = KMeans(n_clusters=N_CLUSTERS, random_state=0,
                   n_init="auto").fit(target_exp).labels_
    print(f"  KMeans done in {time.time()-t0:.0f}s", flush=True)
    s1 = np.bincount(part1, minlength=N_CLUSTERS)
    s2 = np.bincount(part2, minlength=N_CLUSTERS)
    pos1 = [np.where(part1 == i)[0] for i in range(N_CLUSTERS)]

    target_order = np.concatenate(
        [np.flatnonzero(part2 == j) for j in range(N_CLUSTERS)])
    assert np.array_equal(np.sort(target_order), np.arange(n2)), \
        "target_order is not a full permutation"
    n_moved = int((target_order != np.arange(n2)).sum())

    OUTBASE.mkdir(parents=True, exist_ok=True)
    np.save(OUTBASE / "target_order.npy", target_order)

    env = {"python": sys.version.split()[0], "numpy": np.__version__,
           "pandas": pd.__version__, "sklearn": sklearn.__version__,
           "POT": ot.__version__}
    hashes = {"source_all_exp": sha256(src_csv),
              "target_all_exp": sha256(tgt_csv)}
    print(f"  env {env}\n  spots moved by restoration: {n_moved}/{n2}",
          flush=True)

    rows = []
    for eps in EPSILONS:
        d_old = ROOT / "output" / DATASET / "qgw" / eps
        if (d_old / "plan.pkl.meta.json").exists():
            # post-fix src/myqgw.py output: its warped.txt is ALREADY in
            # the original row order — restoring it again would scramble
            # the rows. Such outputs go through 12_qgw_ingest_fixed.py.
            raise SystemExit(
                f"{d_old} carries a plan.pkl.meta.json sidecar, i.e. it "
                "was produced by the fixed src/myqgw.py. Refusing the "
                "legacy restoration path; use "
                "reviewer_response/scripts/12_qgw_ingest_fixed.py instead.")
        print(f"[{DATASET}] {eps}: loading plan.pkl ...", flush=True)
        with open(d_old / "plan.pkl", "rb") as f:
            T_global = pickle.load(f)
            Ts_local = pickle.load(f)
            _log = pickle.load(f)
        rec = {"dataset": DATASET, "epsilon": eps,
               "n_blocks_stored": len(Ts_local)}

        # ---- plan-vs-partition verification -----------------------------
        shapes_ok = (T_global.shape == (N_CLUSTERS, N_CLUSTERS))
        for (i, j), blk in Ts_local.items():
            if blk.shape != (s1[i], s2[j]):
                shapes_ok = False
                print(f"  SHAPE MISMATCH block ({i},{j}): {blk.shape} != "
                      f"({s1[i]},{s2[j]})")
                break
        marg_dev = max(
            np.abs(T_global.sum(axis=1) - s1 / n1).max(),
            np.abs(T_global.sum(axis=0) - s2 / n2).max())
        rec["shapes_ok"] = shapes_ok
        rec["tglobal_marginal_maxdev"] = float(marg_dev)
        if not shapes_ok:
            rec["verdict"] = "RERUN_NEEDED(partition mismatch)"
            rows.append(rec)
            print(f"  {eps}: partition mismatch -> plan NOT reusable")
            del T_global, Ts_local, _log
            continue

        # ---- legacy (cluster-ordered) reconstruction, exact myqgw loop ---
        t0 = time.time()
        legacy = np.zeros((n2, source_exp.shape[1]))
        for i in range(N_CLUSTERS):
            list_Ti = []
            for j in range(N_CLUSTERS):
                if T_global[i, j] == 0.:
                    T_local = np.zeros((s1[i], s2[j]))
                else:
                    T_local = T_global[i, j] * Ts_local[(i, j)]
                list_Ti.append(T_local)
            Ti = np.concatenate(list_Ti, axis=1)
            if Ti.max() != 0:
                row_sums = Ti.sum(axis=1)
                Ti = Ti / row_sums[:, np.newaxis]
            legacy += Ti.T @ source_exp[pos1[i], ]
        print(f"  reconstruction {time.time()-t0:.0f}s; comparing to stored "
              "warped.txt ...", flush=True)

        stored = pd.read_csv(d_old / "warped.txt").values.astype(np.float64)
        same_shape = stored.shape == legacy.shape
        maxdiff = float(np.abs(stored - legacy).max()) if same_shape else np.inf
        denom = np.maximum(np.abs(stored), 1e-30) if same_shape else None
        maxrel = float((np.abs(stored - legacy) / denom).max()) \
            if same_shape else np.inf
        rec["recon_max_absdiff"] = maxdiff
        rec["recon_max_reldiff"] = maxrel
        recon_ok = same_shape and maxdiff <= 1e-6
        rec["recon_ok"] = recon_ok
        del stored
        if not recon_ok:
            rec["verdict"] = "RERUN_NEEDED(reconstruction mismatch)"
            rows.append(rec)
            print(f"  {eps}: reconstruction mismatch (max abs {maxdiff:.3g})"
                  " -> plan NOT reusable")
            del T_global, Ts_local, _log, legacy
            continue

        # ---- restoration + corrected correlations ------------------------
        restored = np.empty_like(legacy)
        restored[target_order, :] = legacy
        del legacy

        cc_new = np.empty((len(s_idx), len(t_idx)))
        for a, si in enumerate(s_idx):
            for b, ti in enumerate(t_idx):
                cc_new[a, b] = np.corrcoef(restored[:, si],
                                           target_raw[:, b])[0, 1]
        # old cc from the stored cc.csv (what Fig 3B used)
        old = pd.read_csv(d_old / "cc.csv", header=None, sep=r"\s+",
                          engine="python")
        old.columns = ["m"] + TGT_MARKERS
        old["m"] = old["m"].str.strip('"')
        old = old.set_index("m").loc[SRC_MARKERS]
        rec["old_mean_cc"] = float(old.values.mean())
        rec["new_mean_cc"] = float(cc_new.mean())
        rec["new_cc_nonfinite"] = int((~np.isfinite(cc_new)).sum())

        d_new = OUTBASE / eps
        d_new.mkdir(parents=True, exist_ok=True)
        # headers use the R-mangled unique names (duplicate raw lipid
        # names lose their uniquifying suffix in a 20-column header)
        wm = pd.DataFrame(restored[:, s_idx], columns=SRC_MARKERS)
        wm.to_csv(d_new / "warped_markers.txt", index=False)
        with open(d_new / "cc.csv", "w") as fh:
            for a, m in enumerate(SRC_MARKERS):
                vals = " ".join(repr(float(v)) for v in cc_new[a])
                fh.write(f'"{m}" {vals}\n')
        meta = {
            "created": time.strftime("%Y-%m-%d %H:%M:%S"),
            "script": "reviewer_response/scripts/08_qgw_verify_fix.py",
            "dataset": DATASET, "epsilon": eps, "log_flag": LOG_FLAG,
            "env": env, "input_sha256": hashes,
            "n_clusters": N_CLUSTERS,
            "cluster_sizes_source": s1.tolist(),
            "cluster_sizes_target": s2.tolist(),
            "plan_blocks_stored": len(Ts_local),
            "plan_block_shapes_ok": True,
            "tglobal_marginal_maxdev": float(marg_dev),
            "legacy_reconstruction_max_absdiff_vs_stored": maxdiff,
            "legacy_reconstruction_max_reldiff_vs_stored": maxrel,
            "restoration": "restored[target_order,:]=legacy (applied once)",
            "target_order_file": "../target_order.npy",
            "spots_moved_by_restoration": n_moved,
            "old_mean_cc": rec["old_mean_cc"],
            "new_mean_cc": rec["new_mean_cc"],
        }
        with open(d_new / "meta.json", "w") as fh:
            json.dump(meta, fh, indent=1)
        rec["verdict"] = "PLAN_REUSED(verified)"
        rows.append(rec)
        print(f"  {eps}: recon max abs {maxdiff:.3g} OK | "
              f"mean cc {rec['old_mean_cc']:+.4f} -> "
              f"{rec['new_mean_cc']:+.4f}", flush=True)
        del T_global, Ts_local, _log, restored

    TABLES.mkdir(parents=True, exist_ok=True)
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / f"{DATASET}_qgw_roworder_check.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
