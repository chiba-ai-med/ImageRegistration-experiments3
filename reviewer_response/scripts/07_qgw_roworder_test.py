"""Row-order unit tests for the qGW transport step (src/myqgw.py).

The transport loop in src/myqgw.py concatenates local plans over target
clusters j = 0..29 and accumulates `Ti.T @ source_exp[position,]` into the
output. The rows of that product are target spots in CLUSTER-CONCATENATED
order (all members of target-cluster 0 in ascending original index, then
cluster 1, ...), but the result was saved as if rows were in the original
spot order. These tests prove the defect on a known identity transport and
pin down the unique correct restoration:

    target_order = np.concatenate([np.flatnonzero(part2 == j)
                                   for j in range(n_clusters)])
    restored[target_order, :] = cluster_ordered          # scatter, once

They fail (assert) on: no restoration, gather instead of scatter
(`cluster_ordered[target_order]`), and double application. They also verify
on the installed POT that (a) ot.lp.emd_1d returns the plan indexed in the
*input* order of its arguments and (b) ot.gromov.format_partitioned_graph
orders within-cluster members by ascending original index, cluster blocks by
sorted label — the two assumptions behind target_order.

Run:  ~/anaconda3/envs/pot_0.9.4/bin/python \
          reviewer_response/scripts/07_qgw_roworder_test.py
Exits 0 with 'ALL TESTS PASSED' only if every check holds.
"""
import numpy as np
import ot


# ---------------------------------------------------------------------------
# Exact copy of the transport loop in src/myqgw.py (the pre-fix behaviour),
# parameterised so the tests can drive it with hand-built plans.
# ---------------------------------------------------------------------------
def transport_loop_legacy(T_global, Ts_local, list_R1_sizes, list_R2_sizes,
                          part1, part2, source_exp, n_clusters):
    """Returns the accumulated matrix exactly as myqgw.py built it
    (rows = target spots in cluster-concatenated order)."""
    n2 = len(part2)
    t_source_exp = np.zeros((n2, source_exp.shape[1]))
    for i in range(n_clusters):
        list_Ti = []
        for j in range(n_clusters):
            if T_global[i, j] == 0.:
                T_local = np.zeros((list_R1_sizes[i], list_R2_sizes[j]))
            else:
                T_local = T_global[i, j] * Ts_local[(i, j)]
            list_Ti.append(T_local)
        Ti = np.concatenate(list_Ti, axis=1)
        if Ti.max() != 0:
            row_sums = Ti.sum(axis=1)
            Ti = Ti / row_sums[:, np.newaxis]
        position = np.where(part1 == i)[0]
        t_source_exp += Ti.T @ source_exp[position, ]
    return t_source_exp


def make_target_order(part2, n_clusters):
    order = np.concatenate([np.flatnonzero(part2 == j)
                            for j in range(n_clusters)])
    assert order.shape[0] == part2.shape[0]
    assert np.array_equal(np.sort(order), np.arange(part2.shape[0])), \
        "target_order must be a permutation covering every row exactly once"
    return order


def restore(cluster_ordered, target_order):
    out = np.empty_like(cluster_ordered)
    out[target_order, :] = cluster_ordered          # scatter, applied once
    return out


# ---------------------------------------------------------------------------
# Reference implementation: dense plan assembled directly in ORIGINAL
# indexing (independent of any concatenation order).
# ---------------------------------------------------------------------------
def dense_reference(T_global, Ts_local, part1, part2, source_exp, n_clusters):
    n1, n2 = len(part1), len(part2)
    T = np.zeros((n1, n2))
    for i in range(n_clusters):
        pos1 = np.flatnonzero(part1 == i)
        for j in range(n_clusters):
            if T_global[i, j] == 0.:
                continue
            pos2 = np.flatnonzero(part2 == j)
            T[np.ix_(pos1, pos2)] = T_global[i, j] * Ts_local[(i, j)]
    rs = T.sum(axis=1, keepdims=True)
    rs[rs == 0] = 1.0
    Tn = T / rs
    return Tn.T @ source_exp                        # original order rows


def identity_case(part, n_clusters, signal):
    """Hand-built identity transport respecting a partition: each spot maps
    to itself. Returns (T_global, Ts_local) in the solver's block format."""
    n = len(part)
    sizes = [int((part == k).sum()) for k in range(n_clusters)]
    T_global = np.zeros((n_clusters, n_clusters))
    Ts_local = {}
    for k in range(n_clusters):
        T_global[k, k] = sizes[k] / n
        Ts_local[(k, k)] = np.eye(sizes[k]) / sizes[k]
    return T_global, Ts_local, sizes


def run_tests():
    failures = []

    def check(name, cond):
        print(("PASS  " if cond else "FAIL  ") + name)
        if not cond:
            failures.append(name)

    # ---- Test 1: the instruction's 4-spot example --------------------------
    # target signal [1,2,3,4] in original order, part2 = [1,0,1,0]
    signal = np.array([[1.], [2.], [3.], [4.]])
    part = np.array([1, 0, 1, 0])
    ncl = 2
    Tg, Tl, sizes = identity_case(part, ncl, signal)
    legacy = transport_loop_legacy(Tg, Tl, sizes, sizes, part, part,
                                   signal, ncl)
    check("T1a legacy output is cluster order [2,4,1,3]",
          np.allclose(legacy.ravel(), [2, 4, 1, 3]))
    order = make_target_order(part, ncl)
    check("T1b target_order == [1,3,0,2]",
          np.array_equal(order, [1, 3, 0, 2]))
    fixed = restore(legacy, order)
    check("T1c restored == [1,2,3,4] (identity reproduced)",
          np.allclose(fixed.ravel(), [1, 2, 3, 4]))
    check("T1d self-correlation of restored == 1",
          np.isclose(np.corrcoef(fixed.ravel(), signal.ravel())[0, 1], 1.0))
    check("T1e legacy (unrestored) self-correlation != 1",
          not np.isclose(np.corrcoef(legacy.ravel(),
                                     signal.ravel())[0, 1], 1.0))
    # failure modes that a wrong fix would produce
    gather = legacy[order, :]                        # WRONG: gather
    check("T1f gather restoration is detected as wrong",
          not np.allclose(gather.ravel(), [1, 2, 3, 4]))
    double = restore(restore(legacy, order), order)  # WRONG: applied twice
    check("T1g double restoration is detected as wrong",
          not np.allclose(double.ravel(), [1, 2, 3, 4]))

    # ---- Test 2: contiguous partition -> restoration is the identity ------
    part_c = np.array([0, 0, 1, 1])
    Tg, Tl, sizes = identity_case(part_c, 2, signal)
    legacy_c = transport_loop_legacy(Tg, Tl, sizes, sizes, part_c, part_c,
                                     signal, 2)
    order_c = make_target_order(part_c, 2)
    check("T2a contiguous partition: legacy already in original order",
          np.allclose(legacy_c.ravel(), [1, 2, 3, 4]))
    check("T2b contiguous partition: restoration is a no-op",
          np.allclose(restore(legacy_c, order_c).ravel(), [1, 2, 3, 4]))

    # ---- Test 3: asymmetric sizes, different partitions, multi-feature ----
    rng = np.random.default_rng(7)
    n1, n2, p, ncl = 23, 31, 4, 3
    part1 = rng.integers(0, ncl, n1)
    part2 = rng.integers(0, ncl, n2)
    while (len(np.unique(part1)) < ncl or len(np.unique(part2)) < ncl
           or np.array_equal(np.sort(np.flatnonzero(part2 == 0)),
                             np.arange((part2 == 0).sum()))):
        part1 = rng.integers(0, ncl, n1)
        part2 = rng.integers(0, ncl, n2)
    src = rng.normal(size=(n1, p))
    s1 = [int((part1 == k).sum()) for k in range(ncl)]
    s2 = [int((part2 == k).sum()) for k in range(ncl)]
    Tg = rng.random((ncl, ncl))
    Tg[rng.random((ncl, ncl)) < 0.3] = 0.0           # some empty blocks
    Tg[np.arange(ncl), np.arange(ncl)] += 0.5        # keep rows nonzero
    Tl = {(i, j): rng.random((s1[i], s2[j]))
          for i in range(ncl) for j in range(ncl) if Tg[i, j] != 0.}
    legacy3 = transport_loop_legacy(Tg, Tl, s1, s2, part1, part2, src, ncl)
    ref3 = dense_reference(Tg, Tl, part1, part2, src, ncl)
    order3 = make_target_order(part2, ncl)
    fixed3 = restore(legacy3, order3)
    check("T3a restored == independent dense-matmul reference (exact)",
          np.allclose(fixed3, ref3, rtol=0, atol=1e-12))
    check("T3b legacy != reference (bug visible on non-contiguous case)",
          not np.allclose(legacy3, ref3))
    check("T3c gather != reference", not np.allclose(
        legacy3[order3, :], ref3))
    check("T3d double != reference", not np.allclose(
        restore(fixed3, order3), ref3))

    # ---- Test 4: POT emd_1d returns the plan in INPUT order ---------------
    xa = rng.normal(size=11)                         # deliberately unsorted
    xb = rng.normal(size=13)
    a = np.full(11, 1 / 11)
    b = np.full(13, 1 / 13)
    G1 = ot.lp.emd_1d(xa, xb, a, b, metric='sqeuclidean', p=1.)
    M = (xa[:, None] - xb[None, :]) ** 2
    G2 = ot.lp.emd(a, b, M)                          # indexed in input order
    check("T4a emd_1d plan == dense emd plan on unsorted inputs",
          np.allclose(G1, G2, atol=1e-12))
    check("T4b emd_1d marginals in input order",
          np.allclose(G1.sum(axis=1), a) and np.allclose(G1.sum(axis=0), b))

    # ---- Test 5: POT format_partitioned_graph member ordering -------------
    n = 17
    pts = rng.normal(size=(n, 2))
    C = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    h = np.full(n, 1 / n)
    part5 = rng.integers(0, 3, n)
    while len(np.unique(part5)) < 3:
        part5 = rng.integers(0, 3, n)
    rep5 = np.array([np.flatnonzero(part5 == k)[0] for k in range(3)])
    CR, list_R, list_h = ot.gromov.format_partitioned_graph(
        C, h, part5, rep5, F=None, M=None, alpha=1.)
    ok = True
    for k in range(3):
        idx = np.flatnonzero(part5 == k)             # ascending original idx
        ok &= np.allclose(list_R[k], C[rep5[k], idx])
        ok &= np.allclose(list_h[k], h[idx])
    check("T5a format_partitioned_graph: members ascending, blocks by label",
          ok)

    # ---- Test 6: end-to-end through the real quantized solver -------------
    rng6 = np.random.default_rng(0)
    n1, n2, ncl = 40, 36, 4
    X1 = rng6.normal(size=(n1, 3))
    X2 = rng6.normal(size=(n2, 3))
    from scipy.spatial import distance
    C1 = distance.cdist(X1, X1); C1 /= C1.max()
    C2 = distance.cdist(X2, X2); C2 /= C2.max()
    h1 = np.full(n1, 1 / n1); h2 = np.full(n2, 1 / n2)
    from sklearn.cluster import KMeans
    p1 = KMeans(ncl, random_state=0, n_init="auto").fit(X1).labels_
    p2 = KMeans(ncl, random_state=0, n_init="auto").fit(X2).labels_
    r1 = ot.gromov.get_graph_representants(C1, p1, rep_method='pagerank')
    r2 = ot.gromov.get_graph_representants(C2, p2, rep_method='pagerank')
    CR1, lR1, lh1 = ot.gromov.format_partitioned_graph(
        C1, h1, p1, r1, F=None, M=None, alpha=1.)
    CR2, lR2, lh2 = ot.gromov.format_partitioned_graph(
        C2, h2, p2, r2, F=None, M=None, alpha=1.)
    Tg6, Tl6, Tfull, _ = ot.gromov.quantized_fused_gromov_wasserstein_partitioned(
        CR1, CR2, lR1, lR2, lh1, lh2, MR=None, alpha=1.,
        build_OT=True, log=True, reg=1e3)
    s1 = [int((p1 == k).sum()) for k in range(ncl)]
    s2 = [int((p2 == k).sum()) for k in range(ncl)]
    ok = all(Tl6[(i, j)].shape == (s1[i], s2[j]) for (i, j) in Tl6)
    check("T6a local plan block shapes match recomputed partition sizes", ok)
    legacy6 = transport_loop_legacy(Tg6, Tl6, s1, s2, p1, p2, X1, ncl)
    ref6 = dense_reference(Tg6, Tl6, p1, p2, X1, ncl)
    fixed6 = restore(legacy6, make_target_order(p2, ncl))
    check("T6b real-solver plans: restored == dense reference",
          np.allclose(fixed6, ref6, atol=1e-12))
    # POT's own build_OT=True full plan is ALSO cluster-ordered on both axes
    src_order = np.concatenate([np.flatnonzero(p1 == i) for i in range(ncl)])
    T_orig = np.zeros_like(Tfull)
    T_orig[np.ix_(src_order, make_target_order(p2, ncl))] = Tfull
    T_ref = np.zeros((n1, n2))
    for (i, j), blk in Tl6.items():
        T_ref[np.ix_(np.flatnonzero(p1 == i),
                     np.flatnonzero(p2 == j))] = Tg6[i, j] * blk
    check("T6c POT build_OT full plan is cluster-ordered on both axes",
          np.allclose(T_orig, T_ref, atol=1e-15))

    print()
    if failures:
        print(f"{len(failures)} TEST(S) FAILED:", failures)
        raise SystemExit(1)
    print("ALL TESTS PASSED  (POT", ot.__version__ + ")")


if __name__ == "__main__":
    run_tests()
