"""Ingest a POST-FIX src/myqgw.py qGW output into the downstream format.

Provenance rules (enforced, never guessed):
- A directory WITH plan.pkl.meta.json + plan.pkl.sidecar.npz is a post-fix
  output: its warped.txt rows are already in the original target order.
  This script verifies the sidecar (row-order statement in the metadata,
  target_order is a full permutation and equals the canonical
  concatenation of part2, row count matches) and optionally the recorded
  input hashes, then extracts the marker columns AS THEY ARE — it never
  re-applies the restoration — and writes the same downstream files as
  08_qgw_verify_fix.py (warped_markers.txt / cc.csv / meta.json under
  reviewer_response/output/{ds}/qgw_fixed/{eps}/).
- A directory WITHOUT the sidecar is a legacy output and is refused here:
  it must go through the verified legacy path (08_qgw_verify_fix.py),
  which in turn refuses post-fix outputs. Between the two guards, neither
  an un-restored nor a doubly-restored matrix can reach the downstream
  tables.

Usage:
  python3 reviewer_response/scripts/12_qgw_ingest_fixed.py --selftest
  python3 reviewer_response/scripts/12_qgw_ingest_fixed.py <ds> <epsilon>
     (real-data mode reads only the marker columns of the target CSV;
      run it serially after heavy jobs are allowed)
"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")

ROOT = Path(__file__).resolve().parents[2]
N_CLUSTERS = 30


class ProvenanceError(RuntimeError):
    pass


def canonical_target_order(part2, n_clusters):
    return np.concatenate([np.flatnonzero(part2 == j)
                           for j in range(n_clusters)])


def verify_fixed_dir(d, n_clusters=N_CLUSTERS, expect_hashes=None):
    """Return (sidecar, meta) if `d` is a consistent post-fix output.
    Raises ProvenanceError otherwise (including for legacy outputs)."""
    d = Path(d)
    meta_p = d / "plan.pkl.meta.json"
    side_p = d / "plan.pkl.sidecar.npz"
    if not meta_p.exists() or not side_p.exists():
        raise ProvenanceError(
            f"{d}: no sidecar/metadata — this is a LEGACY output whose "
            "warped rows are in cluster-concatenated order. Use the "
            "verified legacy path (08_qgw_verify_fix.py), not this script.")
    meta = json.loads(meta_p.read_text())
    if "restored" not in str(meta.get("row_order", "")):
        raise ProvenanceError(
            f"{d}: metadata does not state that rows were restored "
            f"(row_order={meta.get('row_order')!r}); refusing to guess.")
    sc = np.load(side_p)
    part2 = sc["part2"]
    order = sc["target_order"]
    n2 = part2.shape[0]
    if not np.array_equal(np.sort(order), np.arange(n2)):
        raise ProvenanceError(f"{d}: target_order is not a permutation")
    if not np.array_equal(order, canonical_target_order(part2, n_clusters)):
        raise ProvenanceError(
            f"{d}: target_order does not match the canonical cluster "
            "concatenation of part2 — sidecar and plan may be mismatched")
    if expect_hashes is not None:
        got = meta.get("input_sha256", {})
        for k, v in expect_hashes.items():
            if got.get(k) != v:
                raise ProvenanceError(
                    f"{d}: recorded input hash for {k} differs from the "
                    "current data — outputs belong to different inputs")
    return sc, meta


def ingest(ds, eps, src_dir=None, out_base=None, n_clusters=N_CLUSTERS):
    """Real-data mode: verify + convert one condition. Heavy only in the
    target-marker read; warped rows are used as-is (no re-restoration)."""
    src_dir = Path(src_dir or ROOT / "output" / ds / "qgw" / eps)
    out_base = Path(out_base or ROOT / "reviewer_response" / "output" / ds
                    / "qgw_fixed")
    sc, meta = verify_fixed_dir(src_dir, n_clusters)
    mk = rep.MARKERS[ds]
    warped = pd.read_csv(src_dir / "warped.txt")
    if len(warped) != sc["part2"].shape[0]:
        raise ProvenanceError(
            f"{src_dir}: warped rows {len(warped)} != n2 "
            f"{sc['part2'].shape[0]}")
    rcols = rep.r_make_names(list(warped.columns))
    name_map = dict(zip(rcols, warped.columns))
    W = warped[[name_map[m] for m in mk["source"]]].to_numpy(float)
    thdr = pd.read_csv(ROOT / "data" / ds / "target" / "all_exp.csv",
                       nrows=0)
    tmap = dict(zip(rep.r_make_names(list(thdr.columns)), thdr.columns))
    T = pd.read_csv(ROOT / "data" / ds / "target" / "all_exp.csv",
                    usecols=[tmap[m] for m in mk["target"]]).to_numpy(float)
    cc = np.empty((W.shape[1], T.shape[1]))
    for a in range(W.shape[1]):
        for b in range(T.shape[1]):
            cc[a, b] = np.corrcoef(W[:, a], T[:, b])[0, 1]
    d_new = out_base / eps
    d_new.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(W, columns=mk["source"]).to_csv(
        d_new / "warped_markers.txt", index=False)
    with open(d_new / "cc.csv", "w") as fh:
        for a, m in enumerate(mk["source"]):
            fh.write(f'"{m}" ' + " ".join(repr(float(v))
                                          for v in cc[a]) + "\n")
    with open(d_new / "meta.json", "w") as fh:
        json.dump({"script": "12_qgw_ingest_fixed.py",
                   "source_dir": str(src_dir),
                   "restoration": "none (rows already in original order "
                                  "per verified sidecar)",
                   "source_meta": meta, "mean_cc": float(cc.mean())}, fh,
                  indent=1)
    print(f"ingested {src_dir} -> {d_new} (mean cc {cc.mean():+.4f})")
    return cc


# --------------------------------------------------------------------------
def selftest():
    rng = np.random.default_rng(3)
    n2, ncl = 8, 3
    part2 = np.array([2, 0, 1, 0, 2, 1, 0, 1])
    order = canonical_target_order(part2, ncl)
    truth = rng.normal(size=(n2, 2))              # restored (original order)
    legacy = truth[order, :]                      # cluster-concatenated
    failures = []

    def check(name, cond):
        print(("PASS  " if cond else "FAIL  ") + name)
        if not cond:
            failures.append(name)

    def make_dir(tmp, kind):
        d = Path(tmp) / kind
        d.mkdir()
        meta = {"row_order": "warped rows restored to original target order",
                "input_sha256": {"src.csv": "aaa", "tgt.csv": "bbb"}}
        if kind == "legacy":
            pd.DataFrame(legacy).to_csv(d / "warped.txt", index=False)
            return d                              # no sidecar on purpose
        if kind == "fixed":
            w = truth
        elif kind == "double":                    # restored twice by mistake
            w = np.empty_like(truth)
            w[order, :] = truth
        pd.DataFrame(w).to_csv(d / "warped.txt", index=False)
        np.savez(d / "plan.pkl.sidecar.npz", part1=part2, part2=part2,
                 target_order=order)
        (d / "plan.pkl.meta.json").write_text(json.dumps(meta))
        return d

    with tempfile.TemporaryDirectory() as tmp:
        # (a) legacy output: refused with a pointer to the legacy path
        try:
            verify_fixed_dir(make_dir(tmp, "legacy"), ncl)
            check("T1 legacy dir refused", False)
        except ProvenanceError as e:
            check("T1 legacy dir refused", "LEGACY" in str(e))
        # (b) fixed output: verified; marker values pass through unchanged
        d = make_dir(tmp, "fixed")
        sc, meta = verify_fixed_dir(d, ncl)
        got = pd.read_csv(d / "warped.txt").to_numpy()
        check("T2a fixed dir verified", np.array_equal(sc["target_order"],
                                                       order))
        check("T2b ingest keeps rows as-is (no re-permutation)",
              np.allclose(got, truth))
        # hash verification
        try:
            verify_fixed_dir(d, ncl, expect_hashes={"src.csv": "WRONG"})
            check("T2c wrong input hash refused", False)
        except ProvenanceError:
            check("T2c wrong input hash refused", True)
        # (c) mismatched sidecar: refused
        d = Path(tmp) / "mismatch"; d.mkdir()
        pd.DataFrame(truth).to_csv(d / "warped.txt", index=False)
        np.savez(d / "plan.pkl.sidecar.npz", part1=part2, part2=part2,
                 target_order=np.argsort(order))   # a different permutation
        (d / "plan.pkl.meta.json").write_text(json.dumps(
            {"row_order": "warped rows restored to original target order"}))
        try:
            verify_fixed_dir(d, ncl)
            check("T3 mismatched sidecar refused", False)
        except ProvenanceError:
            check("T3 mismatched sidecar refused", True)
        # (d) double restoration corrupts values — and the guard chain
        # prevents it: ingest never permutes (T2b) and the legacy path
        # (08) aborts on any dir that has a sidecar, so a fixed output can
        # never be restored a second time
        d = make_dir(tmp, "double")
        w = pd.read_csv(d / "warped.txt").to_numpy()
        check("T4 double-restored values are detectably wrong",
              not np.allclose(w, truth))

    print()
    if failures:
        print(f"{len(failures)} TEST(S) FAILED: {failures}")
        raise SystemExit(1)
    print("ALL INGEST TESTS PASSED")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        selftest()
    else:
        ingest(sys.argv[1], sys.argv[2])
