"""Ingest a POST-FIX src/myqgw.py qGW output into the downstream format.

Provenance rules (enforced, never guessed):
- A directory WITH plan.pkl.meta.json + plan.pkl.sidecar.npz is a post-fix
  output: its warped.txt rows are already in the original target order.
  Verification covers, against values obtained INDEPENDENTLY by the
  caller (never taken from the metadata itself):
    * SHA-256 of the current source and target input CSVs, matched BY
      ROLE — a metadata key is classified as source/target from its path
      structure, so two files that are both named all_exp.csv can never
      be confused, and swapped hashes are rejected;
    * the requested epsilon (numeric comparison) and the dataset's
      use_log flag (brain 'log', kidney 'nolog', from workflow/ot.smk);
    * n_clusters, part1/part2 lengths and label ranges, target_order a
      full permutation equal to the canonical cluster concatenation;
    * row_order must EQUAL the canonical string written by myqgw.py —
      substring matching would accept 'unrestored'.
  Only then are the marker columns extracted AS THEY ARE (restoration is
  never re-applied) and written in the same downstream format as
  08_qgw_verify_fix.py (warped_markers.txt / cc.csv / meta.json). Nothing
  is written if any check fails.
- A directory WITHOUT the sidecar is a legacy output and is refused here:
  it must go through the verified legacy path (08_qgw_verify_fix.py),
  which in turn refuses post-fix outputs. Between the two guards, neither
  an un-restored nor a doubly-restored matrix can reach the downstream
  tables. (A value-level corruption that leaves consistent metadata —
  e.g. a matrix permuted twice before saving — is NOT detectable here;
  that is guarded inside myqgw.py itself and by 07_qgw_roworder_test.py.)

Usage:
  python3 reviewer_response/scripts/12_qgw_ingest_fixed.py --selftest
  python3 reviewer_response/scripts/12_qgw_ingest_fixed.py <ds> <epsilon>
     (real-data mode reads only the marker columns; run it serially)
"""
import hashlib
import json
import sys
import tempfile
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
rep = import_module("00_replicate_guidedpls")
import cc_stats

ROOT = Path(__file__).resolve().parents[2]
N_CLUSTERS = 30
CANON_ROW_ORDER = "warped rows restored to original target order"
USE_LOG = {"251208": "log", "kidney": "nolog"}   # workflow/ot.smk LOG_FLAG


class ProvenanceError(RuntimeError):
    pass


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def canonical_target_order(part2, n_clusters):
    return np.concatenate([np.flatnonzero(part2 == j)
                           for j in range(n_clusters)])


def _role_of(path_str):
    """Classify a metadata input path as 'source' or 'target' from its
    path components (basenames alone are ambiguous: both are all_exp.csv).
    Returns None if the role cannot be determined unambiguously."""
    parts = [p.lower() for p in PurePosixPath(str(path_str).replace(
        "\\", "/")).parts]
    is_src = "source" in parts
    is_tgt = "target" in parts
    if is_src == is_tgt:                      # neither, or both
        return None
    return "source" if is_src else "target"


def _csv_data_rows(path):
    """Count data rows of a CSV (lines minus header), independently of any
    DataFrame reader, so sidecar lengths are checked against the actual
    file and not against each other."""
    n = 0
    with open(path, "rb") as fh:
        for _ in fh:
            n += 1
    return n - 1


def verify_fixed_dir(d, n_clusters=N_CLUSTERS, expect_hashes=None,
                     expect_epsilon=None, expect_use_log=None,
                     expect_rows=None):
    """Return (sidecar, meta) if `d` is a consistent post-fix output.
    expect_hashes: {'source': sha256, 'target': sha256} computed by the
    caller from the current input files. expect_rows: {'source': n1,
    'target': n2} row counts obtained independently from the current
    CSVs; part1 must label every source row and part2/target_order every
    target row. Raises ProvenanceError on any missing or failed check
    (including for legacy outputs)."""
    d = Path(d)
    meta_p = d / "plan.pkl.meta.json"
    side_p = d / "plan.pkl.sidecar.npz"
    if not meta_p.exists() or not side_p.exists():
        raise ProvenanceError(
            f"{d}: no sidecar/metadata — this is a LEGACY output whose "
            "warped rows are in cluster-concatenated order. Use the "
            "verified legacy path (08_qgw_verify_fix.py), not this script.")
    meta = json.loads(meta_p.read_text())

    if meta.get("row_order") != CANON_ROW_ORDER:
        raise ProvenanceError(
            f"{d}: row_order is {meta.get('row_order')!r}, expected exactly "
            f"{CANON_ROW_ORDER!r}; refusing to guess the row order.")
    if int(meta.get("n_clusters", -1)) != n_clusters:
        raise ProvenanceError(
            f"{d}: n_clusters {meta.get('n_clusters')!r} != {n_clusters}")
    if expect_epsilon is not None:
        got = meta.get("epsilon")
        if got is None or float(got) != float(expect_epsilon):
            raise ProvenanceError(
                f"{d}: epsilon {got!r} does not equal the requested "
                f"{expect_epsilon!r}")
    if expect_use_log is not None:
        if meta.get("use_log") != expect_use_log:
            raise ProvenanceError(
                f"{d}: use_log {meta.get('use_log')!r} != expected "
                f"{expect_use_log!r} for this dataset")

    if expect_hashes is not None:
        rec = meta.get("input_sha256")
        if not isinstance(rec, dict) or len(rec) != 2:
            raise ProvenanceError(
                f"{d}: metadata lacks the two input_sha256 entries")
        by_role = {}
        for k, v in rec.items():
            role = _role_of(k)
            if role is None:
                raise ProvenanceError(
                    f"{d}: cannot classify recorded input path {k!r} as "
                    "source or target; refusing to match by basename")
            if role in by_role:
                raise ProvenanceError(
                    f"{d}: two recorded inputs classify as {role!r}")
            by_role[role] = v
        for role in ("source", "target"):
            if role not in by_role:
                raise ProvenanceError(f"{d}: no recorded {role} input")
            if role not in expect_hashes:
                raise ProvenanceError(f"caller gave no expected {role} hash")
            if by_role[role] != expect_hashes[role]:
                raise ProvenanceError(
                    f"{d}: recorded {role} input hash differs from the "
                    "current data — outputs belong to different inputs")

    sc = np.load(side_p)
    for key in ("part1", "part2", "target_order"):
        if key not in sc:
            raise ProvenanceError(f"{d}: sidecar lacks {key!r}")
    part1 = np.asarray(sc["part1"])
    part2 = np.asarray(sc["part2"])
    for name, part in (("part1", part1), ("part2", part2)):
        if part.ndim != 1 or part.shape[0] < 1:
            raise ProvenanceError(f"{d}: {name} is empty or not 1-D")
        if not (np.issubdtype(part.dtype, np.integer)
                or (np.isfinite(part).all()
                    and np.array_equal(part, np.floor(part)))):
            raise ProvenanceError(
                f"{d}: {name} labels are not integers (dtype {part.dtype})")
        if part.min() < 0 or part.max() >= n_clusters:
            raise ProvenanceError(
                f"{d}: {name} labels outside [0, {n_clusters})")
    if expect_rows is not None:
        for name, part, role in (("part1", part1, "source"),
                                 ("part2", part2, "target")):
            want = expect_rows.get(role)
            if want is None:
                raise ProvenanceError(
                    f"caller gave no expected {role} row count")
            if part.shape[0] != want:
                raise ProvenanceError(
                    f"{d}: {name} has {part.shape[0]} labels but the "
                    f"{role} CSV has {want} data rows — the plan does not "
                    "belong to these inputs")
    order = np.asarray(sc["target_order"])
    n2 = part2.shape[0]
    if order.shape[0] != n2:
        raise ProvenanceError(
            f"{d}: target_order length {order.shape[0]} != part2 length {n2}")
    if not np.array_equal(np.sort(order), np.arange(n2)):
        raise ProvenanceError(f"{d}: target_order is not a permutation")
    if not np.array_equal(order, canonical_target_order(part2, n_clusters)):
        raise ProvenanceError(
            f"{d}: target_order does not match the canonical cluster "
            "concatenation of part2 — sidecar and plan may be mismatched")
    return sc, meta


def ingest(ds, eps, src_dir=None, out_base=None, data_dir=None,
           markers=None, n_clusters=N_CLUSTERS, use_log=None):
    """Verify + convert one post-fix condition. The warped rows are used
    exactly as stored (no re-restoration). Nothing is written unless every
    provenance check passes."""
    src_dir = Path(src_dir or ROOT / "output" / ds / "qgw" / str(eps))
    out_base = Path(out_base or ROOT / "reviewer_response" / "output" / ds
                    / "qgw_fixed")
    data_dir = Path(data_dir or ROOT / "data" / ds)
    mk = markers or rep.MARKERS[ds]
    if use_log is None:
        use_log = USE_LOG.get(ds)

    src_csv = data_dir / "source" / "all_exp.csv"
    tgt_csv = data_dir / "target" / "all_exp.csv"
    expect = {"source": sha256_file(src_csv), "target": sha256_file(tgt_csv)}
    nrows = {"source": _csv_data_rows(src_csv),
             "target": _csv_data_rows(tgt_csv)}
    sc, meta = verify_fixed_dir(src_dir, n_clusters, expect_hashes=expect,
                                expect_epsilon=float(str(eps)),
                                expect_use_log=use_log,
                                expect_rows=nrows)

    W = cc_stats.read_cols_roundtrip(src_dir / "warped.txt", mk["source"],
                                     rep.r_make_names)
    if W.shape[0] != nrows["target"]:
        raise ProvenanceError(
            f"{src_dir}: warped has {W.shape[0]} rows but the target CSV "
            f"has {nrows['target']} data rows")
    T = cc_stats.read_cols_roundtrip(tgt_csv, mk["target"],
                                     rep.r_make_names)
    if T.shape[0] != W.shape[0]:
        raise ProvenanceError(
            f"{tgt_csv}: {T.shape[0]} target rows != {W.shape[0]} warped")
    cc = cc_stats.stable_pearson(W, T)        # len(src) x len(tgt), ordered

    d_new = out_base / str(eps)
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
                   "input_sha256_verified": expect,
                   "source_meta": meta,
                   "mean_cc": float(np.nanmean(cc))}, fh, indent=1)
    print(f"ingested {src_dir} -> {d_new} (mean cc {np.nanmean(cc):+.4f})")
    return cc


# --------------------------------------------------------------------------
def selftest():
    rng = np.random.default_rng(3)
    ncl = 3
    # deliberately ASYMMETRIC healthy sizes: 5 source rows / 8 target rows
    part1 = np.array([0, 2, 1, 0, 1])         # one label per source row
    part2 = np.array([2, 0, 1, 0, 2, 1, 0, 1])
    n2 = part2.shape[0]
    order = canonical_target_order(part2, ncl)
    mk = {"source": ["A", "B"], "target": ["G1", "G2"]}
    g1 = rng.normal(size=n2)
    g2 = rng.normal(size=n2)
    # truth in ORIGINAL row order: A == G1 (corr +1), B == -G2 (corr -1)
    truth = np.column_stack([g1, -g2])
    legacy = truth[order, :]                  # cluster-concatenated
    failures = []

    def check(name, cond):
        print(("PASS  " if cond else "FAIL  ") + name)
        if not cond:
            failures.append(name)

    def expect_error(name, fn, needle=""):
        try:
            fn()
            check(name, False)
        except ProvenanceError as e:
            check(name, needle in str(e))

    def write_inputs(tmp):
        data = Path(tmp) / "data"
        (data / "source").mkdir(parents=True)
        (data / "target").mkdir(parents=True)
        pd.DataFrame({"A": rng.normal(size=5), "B": rng.normal(size=5)}
                     ).to_csv(data / "source" / "all_exp.csv", index=False)
        # target CSV columns deliberately in REVERSED order (G2 first):
        # read_cols_roundtrip must reorder to mk['target'] = [G1, G2]
        pd.DataFrame({"G2": g2, "G1": g1}).to_csv(
            data / "target" / "all_exp.csv", index=False)
        return data

    def make_meta(data, **over):
        m = {"input_sha256": {
                str(data / "source" / "all_exp.csv"):
                    sha256_file(data / "source" / "all_exp.csv"),
                str(data / "target" / "all_exp.csv"):
                    sha256_file(data / "target" / "all_exp.csv")},
             "epsilon": 1e10, "use_log": "log", "n_clusters": ncl,
             "row_order": CANON_ROW_ORDER}
        m.update(over)
        return m

    def make_dir(tmp, name, warped, meta, sidecar=True, order_arr=None,
                 part1_arr=None):
        d = Path(tmp) / name
        d.mkdir()
        pd.DataFrame(warped, columns=mk["source"]).to_csv(
            d / "warped.txt", index=False)
        if sidecar:
            np.savez(d / "plan.pkl.sidecar.npz",
                     part1=part1 if part1_arr is None else part1_arr,
                     part2=part2,
                     target_order=order if order_arr is None else order_arr)
        if meta is not None:
            (d / "plan.pkl.meta.json").write_text(json.dumps(meta))
        return d

    with tempfile.TemporaryDirectory() as tmp:
        data = write_inputs(tmp)
        out = Path(tmp) / "out"

        def run(d, eps=1e10, use_log="log", ddir=data, out_base=None):
            return ingest("selftest", eps, src_dir=d,
                          out_base=out_base or out, data_dir=ddir,
                          markers=mk, n_clusters=ncl, use_log=use_log)

        # (a) correct post-fix output: full end-to-end ingest
        d_ok = make_dir(tmp, "fixed", truth, make_meta(data))
        cc = run(d_ok)
        check("T1a end-to-end ingest (asymmetric 5x8 sizes): "
              "corr(A,G1)=+1 and corr(B,G2)=-1 "
              "despite reversed target CSV column order",
              np.isclose(cc[0, 0], 1.0) and np.isclose(cc[1, 1], -1.0))
        got = pd.read_csv(out / str(1e10) / "warped_markers.txt")
        check("T1b ingest keeps rows as-is (no re-permutation)",
              np.allclose(got.to_numpy(), truth)
              and list(got.columns) == mk["source"])

        # (b) wrong input hash (role-aware): refused before writing
        d_bad = make_dir(tmp, "hash", truth, make_meta(
            data, input_sha256={
                str(data / "source" / "all_exp.csv"): "0" * 64,
                str(data / "target" / "all_exp.csv"):
                    sha256_file(data / "target" / "all_exp.csv")}))
        expect_error("T2a wrong source hash refused", lambda: run(d_bad),
                     "source input hash differs")
        # swapped roles: the source-path key carries the target's hash
        d_swap = make_dir(tmp, "swap", truth, make_meta(
            data, input_sha256={
                str(data / "source" / "all_exp.csv"):
                    sha256_file(data / "target" / "all_exp.csv"),
                str(data / "target" / "all_exp.csv"):
                    sha256_file(data / "source" / "all_exp.csv")}))
        expect_error("T2b swapped source/target hashes refused",
                     lambda: run(d_swap), "hash differs")
        # unclassifiable path: neither 'source' nor 'target' component
        d_amb = make_dir(tmp, "amb", truth, make_meta(
            data, input_sha256={
                str(Path(tmp) / "x" / "all_exp.csv"): "1" * 64,
                str(data / "target" / "all_exp.csv"):
                    sha256_file(data / "target" / "all_exp.csv")}))
        expect_error("T2c unclassifiable recorded path refused",
                     lambda: run(d_amb), "classify")

        # (c) epsilon mismatch (numeric comparison)
        d_eps = make_dir(tmp, "eps", truth, make_meta(data, epsilon=1e11))
        expect_error("T3 epsilon mismatch refused",
                     lambda: run(d_eps, eps=1e10), "epsilon")

        # (d) use_log mismatch
        d_log = make_dir(tmp, "log", truth, make_meta(data, use_log="nolog"))
        expect_error("T4 use_log mismatch refused", lambda: run(d_log),
                     "use_log")

        # (e) row_order must match EXACTLY — 'unrestored' contains the
        # substring 'restored' and must still be refused
        d_row = make_dir(tmp, "row", legacy, make_meta(
            data, row_order="warped rows unrestored to original target "
                            "order"))
        expect_error("T5 'unrestored' row_order refused (no substring "
                     "match)", lambda: run(d_row), "row_order")

        # (f) corrupted sidecar: target_order not the canonical order
        d_sc = make_dir(tmp, "sc", truth, make_meta(data),
                        order_arr=np.argsort(order))
        expect_error("T6a corrupted sidecar (wrong permutation) refused",
                     lambda: run(d_sc), "canonical")
        d_sc2 = make_dir(tmp, "sc2", truth, make_meta(data),
                         order_arr=order[:-1])
        expect_error("T6b truncated target_order refused",
                     lambda: run(d_sc2), "target_order length")

        # (f2) sidecar lengths vs the ACTUAL CSV row counts: only part1
        # is wrong (the target side stays consistent) — this is exactly
        # the inconsistency the old fixture carried silently
        d_p1 = make_dir(tmp, "p1len", truth, make_meta(data),
                        part1_arr=part2)       # 8 labels for 5 source rows
        expect_error("T6c part1 length != source CSV rows refused",
                     lambda: run(d_p1),
                     "part1 has 8 labels but the source CSV has 5")
        d_p1f = make_dir(tmp, "p1int", truth, make_meta(data),
                         part1_arr=np.array([0.0, 2.0, 1.5, 0.0, 1.0]))
        expect_error("T6d non-integer part1 labels refused",
                     lambda: run(d_p1f), "not integers")

        # (g) legacy output (no sidecar): routed to 08
        d_leg = make_dir(tmp, "legacy", legacy, None, sidecar=False)
        expect_error("T7 legacy dir refused with pointer to 08",
                     lambda: run(d_leg), "LEGACY")

        # (h) double restoration leaves consistent metadata: the value-
        # level corruption is NOT detectable from metadata (documented;
        # guarded in myqgw.py / 07 tests) — but ingest never permutes
        dbl = np.empty_like(truth)
        dbl[order, :] = truth
        d_dbl = make_dir(tmp, "double", dbl, make_meta(data))
        cc_dbl = run(d_dbl)
        got_dbl = pd.read_csv(out / str(1e10) / "warped_markers.txt")
        check("T8a double-restored input passes metadata checks "
              "(documented limitation); rows pass through unchanged",
              np.allclose(got_dbl.to_numpy(), dbl))
        check("T8b double-restored values are detectably wrong at the "
              "value level (corr != +1/-1)",
              not (np.isclose(cc_dbl[0, 0], 1.0)
                   and np.isclose(cc_dbl[1, 1], -1.0)))

        # (i) a refused ingest against a fresh output dir writes nothing
        out2 = Path(tmp) / "out2"
        try:
            run(d_bad, out_base=out2)
        except ProvenanceError:
            pass
        check("T9 refused ingest writes no files",
              not out2.exists() or not any(out2.rglob("*")))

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
