"""Exact single-round hook distance of a translation-invariant syndrome schedule, with the C search engine.

Fault model: single data-qubit errors plus hook errors. A fault on an X-check ancilla before its j-th CNOT spreads X
onto the remaining slots s_j..s_6 (Z-check ancillas likewise spread Z backwards onto later controls). So the X-type
fault columns are the data qubits plus, for every X-check h and suffix length l = 2..5, the suffix of x_order; the
Z-type ones likewise with z_order and the Z-checks.
d_hook^X = minimum number of X-type faults whose data effect commutes with all Z-checks and flips a Z-logical
(symmetrically for Z). Search: dfs_cert with one anchor per column type (type t anchored at h = 0, columns of earlier
types excluded; valid by translation invariance), the fractional-cover bound, no X-check overlap prune (it assumes
data-only supports).
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, dfs, set_bound_mode
from circuits import supports, logical_supports


def fault_columns(G, A, B, kind, order):
    """kind 'X': X-type faults (data + X-check hooks); 'Z': Z-type faults. Returns list of (type, h, data set)."""
    m = G.m
    n = 2 * m
    X, Z = supports(G, A, B)
    rows = X if kind == 'X' else Z
    cols = [(0, q % m if q < m else q - m, (q,)) for q in range(n)]
    cols = [((0 if q < m else 1), (q if q < m else q - m), (q,)) for q in range(n)]
    for l in range(2, 6):
        for h in range(m):
            suf = tuple(rows[h][j] for j in list(order)[6 - l:])
            cols.append((1 + l, h, suf))
    return cols


def hook_distance(G, A, B, kind, order, W, nlim=10**13):
    """None if no logical fault set of weight <= W exists (exact), else the weight found."""
    m = G.m
    n = 2 * m
    X, Z = supports(G, A, B)
    Xl, Zl = logical_supports(G, A, B)
    detect = Z if kind == 'X' else X          # X-type errors are detected by Z-checks
    logs = Zl if kind == 'X' else Xl          # and flip Z-logicals
    cols = fault_columns(G, A, B, kind, order)
    N = len(cols)
    qcheck = [[] for _ in range(n)]
    for t, row in enumerate(detect):
        for q in row:
            qcheck[q].append(t)
    col_checks = []
    for (_, _, s) in cols:
        par = {}
        for q in s:
            for t in qcheck[q]:
                par[t] = par.get(t, 0) ^ 1
        col_checks.append(sorted(t for t, v in par.items() if v))
    rows_of = [[] for _ in range(m)]
    for ci, cc in enumerate(col_checks):
        for t in cc:
            rows_of[t].append(ci)
    zoff = np.zeros(m + 1, np.int32); zoff[1:] = np.cumsum([len(r) for r in rows_of])
    zidx = np.array([c for r in rows_of for c in r], np.int32)
    qzoff = np.zeros(N + 1, np.int32); qzoff[1:] = np.cumsum([len(c) for c in col_checks])
    qzidx = np.array([t for c in col_checks for t in c], np.int32)
    C = dict(n=N, nz=m, nx=0, zoff=zoff, zidx=zidx, qzoff=qzoff, qzidx=qzidx,
             qxoff=np.zeros(N + 1, np.int32), qxidx=np.zeros(1, np.int32), xhalf=np.zeros(1, np.int32))
    Wd = (N + 63) // 64
    lsets = [set(L) for L in logs]
    zlog = np.zeros(len(logs) * Wd, np.uint64)
    for j, L in enumerate(lsets):
        for ci, (_, _, s) in enumerate(cols):
            if sum(1 for q in s if q in L) % 2:
                zlog[j * Wd + ci // 64] |= np.uint64(1) << np.uint64(ci % 64)
    set_bound_mode(1)
    types = sorted({c[0] for c in cols})
    total = 0
    for ti, t in enumerate(types):
        anchor = next(ci for ci, c in enumerate(cols) if c[0] == t and c[1] == 0)
        excl = np.array([1 if c[0] in types[:ti] else 0 for c in cols], np.int8)
        rv, w, nodes, supp = dfs(C, len(logs), zlog, anchor, excl, W, fixed=1, nlim=nlim)
        total += nodes
        if rv == -1:
            return 'aborted', total
        if rv == 1:
            return w, total
    return None, total


def hook_profile(G, A, B, x_order, z_order, d):
    """exact d_hook for both types: search W = d-1 (None means d_hook = d, since a data logical has weight d)"""
    out = {}
    for kind, order in (('X', x_order), ('Z', z_order)):
        r, nodes = hook_distance(G, A, B, kind, order, d - 1)
        if r is None:
            out[kind] = d
        else:
            w = r
            while True:   # tighten to the exact minimum
                r2, n2 = hook_distance(G, A, B, kind, order, w - 1)
                nodes += n2
                if r2 is None or r2 == 'aborted':
                    break
                w = r2
            out[kind] = w
        out[kind + '_nodes'] = nodes
    return out
