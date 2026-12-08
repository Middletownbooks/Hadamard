"""Second, independently written exact search (numba), sharing no code with qcode.c.

Same theorem (report/ldpc_census_20261208.md section 1), different implementation: checks are built here from the
group tables, the Z-logical basis comes from sat_check.z_logicals (Python-integer linear algebra), and the recursion
is an explicit-stack loop. Usage: dfs_numba.py '<json {qs, A, B, W}>'
"""
import sys, os, json, time
import numpy as np
import numba as nb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group
from xcheck import matrices
from sat_check import z_logicals


@nb.njit(cache=True, inline='always')
def _tog(t, par, ul, up, cnt):
    par[t] ^= 1
    if par[t]:
        up[t] = cnt[0]
        ul[cnt[0]] = t
        cnt[0] += 1
    else:
        cnt[0] -= 1
        p = up[t]
        last = ul[cnt[0]]
        ul[p] = last
        up[last] = p


@nb.njit(cache=True)
def search(n, zq, qz, qx, xcap, lpar, anchor, preex, W, sdepth, sid, smod, frac):
    """zq[t]: qubits of Z-check t (-1 padded); qz[q], qx[q]: checks of qubit q; lpar[q]: bitmask of logicals hit by q.
    Returns (found_weight or -1, nodes)."""
    nz = zq.shape[0]
    nx = xcap.shape[0]
    state = np.zeros(n, np.int8)          # 0 free, 1 in, 2 out
    for q in range(n):
        if preex[q]:
            state[q] = 2
    par = np.zeros(nz, np.int8)
    ul = np.zeros(nz, np.int64)
    up = np.zeros(nz, np.int64)
    cnt = np.zeros(1, np.int64)
    xo = np.zeros(nx, np.int32)
    nun = 0
    lm = np.int64(0)
    wt = 0
    # stack frames: chosen check, position in its qubit list, number of exclusions made
    MAXD = W + 2
    chk = np.zeros(MAXD, np.int64)
    pos = np.zeros(MAXD, np.int64)
    exq = np.full((MAXD, zq.shape[1]), -1, np.int64)
    nex = np.zeros(MAXD, np.int64)
    added = np.full(MAXD, -1, np.int64)
    nodes = 0
    sctr = np.zeros(1, np.int64)
    maxcw = 1
    for q in range(n):
        c = 0
        for t in qz[q]:
            if t >= 0:
                c += 1
        if c > maxcw:
            maxcw = c

    # include anchor
    state[anchor] = 1; wt = 1
    for t in qz[anchor]:
        if t >= 0:
            _tog(t, par, ul, up, cnt)
    for s in qx[anchor]:
        if s >= 0:
            xo[s] += 1
    lm ^= lpar[anchor]
    depth = 0
    fresh = True
    while depth >= 0:
        if fresh:
            nodes += 1
            fresh = False
            dead = False
            nun = cnt[0]
            if nun == 0:
                if lm != 0:
                    return wt, nodes
                dead = True
            elif wt + (nun + maxcw - 1) // maxcw > W:
                dead = True
            elif smod > 1 and depth == sdepth and (sctr[0] % smod != sid):
                sctr[0] += 1
                dead = True
            else:
                if smod > 1 and depth == sdepth:
                    sctr[0] += 1
                # choose unsatisfied Z-check with fewest free qubits; fractional cover bound (if frac):
                # each unsatisfied check t needs a new qubit; mt = most unsatisfied checks any free qubit of t
                # touches; sum over t of 1/mt <= number of qubits still to add.
                best = -1; bu = 1 << 30
                need = 0.0
                for ii in range(nun):
                    t = ul[ii]
                    if True:
                        u = 0
                        mt = 0
                        for j in range(zq.shape[1]):
                            q = zq[t, j]
                            if q >= 0 and state[q] == 0:
                                u += 1
                                if frac:
                                    cq = 0
                                    for tt in qz[q]:
                                        if tt >= 0 and par[tt]:
                                            cq += 1
                                    if cq > mt:
                                        mt = cq
                        if u == 0:
                            bu = 0
                            break
                        if frac:
                            need += 1.0 / mt
                        if u < bu:
                            bu = u; best = t
                if bu == 0:
                    dead = True
                elif frac and wt + int(np.ceil(need - 1e-9)) > W:
                    dead = True
                else:
                    chk[depth] = best; pos[depth] = 0; nex[depth] = 0
            if dead:
                # pop: undo the qubit that led here
                depth -= 1
                if depth >= 0:
                    q = added[depth]
                    state[q] = 0; wt -= 1
                    for t in qz[q]:
                        if t >= 0:
                            _tog(t, par, ul, up, cnt)
                    for s in qx[q]:
                        if s >= 0:
                            xo[s] -= 1
                    lm ^= lpar[q]
                    state[q] = 2; exq[depth, nex[depth]] = q; nex[depth] += 1
                continue
        # advance in frame `depth`
        t = chk[depth]
        moved = False
        while pos[depth] < zq.shape[1]:
            q = zq[t, pos[depth]]
            pos[depth] += 1
            if q < 0 or state[q] != 0:
                continue
            ok = True
            for s in qx[q]:
                if s >= 0 and xo[s] + 1 > xcap[s]:
                    ok = False
            if not ok:
                state[q] = 2; exq[depth, nex[depth]] = q; nex[depth] += 1
                continue
            state[q] = 1; wt += 1
            for tt in qz[q]:
                if tt >= 0:
                    _tog(tt, par, ul, up, cnt)
            for s in qx[q]:
                if s >= 0:
                    xo[s] += 1
            lm ^= lpar[q]
            added[depth] = q
            depth += 1
            fresh = True
            moved = True
            break
        if moved:
            continue
        # frame exhausted: release exclusions, pop
        for i in range(nex[depth]):
            state[exq[depth, i]] = 0
        depth -= 1
        if depth >= 0:
            q = added[depth]
            state[q] = 0; wt -= 1
            for tt in qz[q]:
                if tt >= 0:
                    _tog(tt, par, ul, up, cnt)
            for s in qx[q]:
                if s >= 0:
                    xo[s] -= 1
            lm ^= lpar[q]
            state[q] = 2; exq[depth, nex[depth]] = q; nex[depth] += 1
    return -1, nodes


def run(qs, A, B, W, sid=0, smod=1, sdepth=3, frac=0):
    G = Group(tuple(qs))
    HX, HZ = matrices(G, A, B)
    n, m = 2 * G.m, G.m
    Z = z_logicals(HX, HZ, n)
    assert len(Z) <= 62
    zq = np.array([np.nonzero(r)[0] for r in HZ], np.int64)
    qz = np.array([np.nonzero(HZ[:, q])[0] for q in range(n)], np.int64)
    qx = np.array([np.nonzero(HX[:, q])[0] for q in range(n)], np.int64)
    xcap = np.array([int(r.sum()) // 2 for r in HX], np.int32)
    lpar = np.array([sum(1 << j for j, z in enumerate(Z) if z >> q & 1) for q in range(n)], np.int64)
    out = {}
    tot = 0
    for name, anchor, pre in (('L0', 0, np.zeros(n, np.int8)), ('R0_right_only', m, np.r_[np.ones(m, np.int8), np.zeros(m, np.int8)])):
        w, nodes = search(n, zq, qz, qx, xcap, lpar, anchor, pre, W, sdepth, sid, smod, frac)
        tot += nodes
        out[name] = dict(found_weight=int(w), nodes=int(nodes))
        if w >= 0:
            break
    return dict(n=n, k_logicals=len(Z), W=W, runs=out, nodes=tot,
                no_logical_le_W=all(v['found_weight'] < 0 for v in out.values()) and len(out) == 2)


if __name__ == '__main__':
    spec = json.loads(sys.argv[1])
    t = time.time()
    r = run(spec['qs'], spec['A'], spec['B'], spec['W'], spec.get('sid', 0), spec.get('smod', 1), spec.get('sdepth', 3), spec.get('frac', 0))
    r.update(sid=spec.get('sid', 0), smod=spec.get('smod', 1), frac=spec.get('frac', 0))
    r.update(qs=spec['qs'], A=spec['A'], B=spec['B'], secs=round(time.time() - t, 1))
    print(json.dumps(r), flush=True)
