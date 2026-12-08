"""Python side of the two-block code census: abelian groups, automorphism generators, codes, ctypes bindings.

Run scripts from the repo root (python3 theory/ldpc/<script>.py).
"""
import ctypes, itertools, os
from math import gcd
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_so, _src = os.path.join(HERE, 'libqcode.so'), os.path.join(HERE, 'qcode.c')
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(_src):
    import subprocess
    subprocess.check_call(['gcc', '-O3', '-march=native', '-fPIC', '-shared', '-o', _so, _src, '-lm'])
_lib = ctypes.CDLL(_so)
IP = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')
UP = np.ctypeslib.ndpointer(dtype=np.uint64, flags='C_CONTIGUOUS')
CP = np.ctypeslib.ndpointer(dtype=np.int8, flags='C_CONTIGUOUS')
LP = np.ctypeslib.ndpointer(dtype=np.int64, flags='C_CONTIGUOUS')
_lib.analyze.argtypes = [ctypes.c_int, IP, IP, IP, ctypes.c_int, IP, ctypes.c_int, ctypes.c_int, ctypes.c_uint64, IP, UP, UP]
_lib.analyze.restype = ctypes.c_int
_lib.dfs_cert.argtypes = [ctypes.c_int, ctypes.c_int, IP, IP, IP, IP, ctypes.c_int, IP, IP, IP, ctypes.c_int, UP,
                          ctypes.c_int, CP, ctypes.c_int, ctypes.c_int, ctypes.c_longlong, ctypes.c_int, ctypes.c_int,
                          ctypes.c_int, LP, IP]
_lib.dfs_cert.restype = ctypes.c_int
_lib.set_bound_mode.argtypes = [ctypes.c_int]
_lib.set_stop_at.argtypes = [ctypes.c_int]


def set_stop_at(s):
    _lib.set_stop_at(int(s))


def set_bound_mode(b):
    _lib.set_bound_mode(int(b))


def factorint(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def partitions(e, maxpart=None):
    if maxpart is None:
        maxpart = e
    if e == 0:
        yield ()
        return
    for first in range(min(e, maxpart), 0, -1):
        for rest in partitions(e - first, first):
            yield (first,) + rest


def abelian_types(m):
    """all abelian groups of order m as tuples of prime-power cyclic orders (grouped by prime)"""
    f = factorint(m)
    per = [[tuple(p ** a for a in part) for part in partitions(e)] for p, e in sorted(f.items())]
    for combo in itertools.product(*per):
        yield tuple(x for part in combo for x in part)


class Group:
    """G = Z_{q1} x ... x Z_{qr}, q_i prime powers. Elements indexed in mixed radix."""

    def __init__(self, qs):
        self.qs = tuple(qs)
        self.m = int(np.prod(qs)) if qs else 1
        self.coords = np.array(np.unravel_index(np.arange(self.m), self.qs)).T.reshape(self.m, len(self.qs))
        self.mods = np.array(self.qs)
        C = self.coords
        self.add = self.idx(C[:, None, :] + C[None, :, :]).astype(np.int32)
        self.neg = self.idx(-C).astype(np.int32)

    def idx(self, c):
        c = np.asarray(c) % self.mods
        return np.ravel_multi_index(tuple(np.moveaxis(c, -1, 0)), self.qs)

    def name(self):
        return 'x'.join(f'Z{q}' for q in self.qs) if self.qs else 'Z1'

    def aut_generators(self):
        """generators of (a subgroup of, normally all of) Aut(G) as index permutations:
        unit scalings of each cyclic factor, elementary transvections e_i -> e_i + t e_j, swaps of equal factors."""
        r, qs = len(self.qs), self.qs
        prime = [min(factorint(q)) for q in qs]
        gens = []

        def perm_from_images(img):  # img[i] = coordinate vector of the image of e_i
            M = np.array(img)  # r x r
            return self.idx(self.coords @ M)

        for i in range(r):
            q = qs[i]
            us = [2, 3, 5, 7, 11, 13, q - 1] if q > 2 else []
            for u in us:
                if 1 < u < q and gcd(u, q) == 1:
                    img = [np.eye(r, dtype=int)[j] for j in range(r)]
                    img[i] = img[i] * u
                    gens.append(perm_from_images(img))
            for j in range(r):
                if j == i or prime[j] != prime[i]:
                    continue
                t = qs[j] // qs[i] if qs[j] > qs[i] else 1
                img = [np.eye(r, dtype=int)[a] for a in range(r)]
                img[i] = img[i].copy()
                img[i][j] = t
                gens.append(perm_from_images(img))
                if qs[j] == qs[i] and j > i:
                    img = [np.eye(r, dtype=int)[a] for a in range(r)]
                    img[i], img[j] = img[j], img[i]
                    gens.append(perm_from_images(img))
        out = []
        for g in gens:
            g = np.asarray(g, dtype=np.int64)
            assert len(set(g.tolist())) == self.m
            assert all(self.add[g[x], g[y]] == g[self.add[x, y]] for x in range(min(self.m, 7)) for y in range(self.m))
            out.append(g)
        return out


def analyze(G, A, B, iters=200, seed=1):
    m, n = G.m, 2 * G.m
    W = (n + 63) // 64
    out = np.zeros(8, np.int32)
    zlog = np.zeros(n * W, np.uint64)
    best = np.zeros(W, np.uint64)
    A = np.ascontiguousarray(A, np.int32)
    B = np.ascontiguousarray(B, np.int32)
    k = _lib.analyze(m, G.add.ravel(), G.neg, A, len(A), B, len(B), iters, seed, out, zlog, best)
    res = dict(k=int(out[0]), rX=int(out[1]), rZ=int(out[2]), kz=int(out[3]), dub=int(out[4]) if k > 0 and iters >= 0 else None)
    res['zlog'] = zlog[:max(res['kz'], 1) * W].copy()
    res['best'] = np.nonzero(np.unpackbits(best.view(np.uint8), bitorder='little')[:n])[0] if k > 0 and iters > 0 else None
    return res


def checks(G, A, B):
    """CSR structures for the exact search (X-logical search)."""
    m, n = G.m, 2 * G.m
    add, neg = G.add, G.neg
    Z = [[int(add[h, neg[b]]) for b in B] + [m + int(add[h, neg[a]]) for a in A] for h in range(m)]
    X = [[int(add[h, a]) for a in A] + [m + int(add[h, b]) for b in B] for h in range(m)]

    def csr(rows, ncols):
        off = np.zeros(len(rows) + 1, np.int32)
        off[1:] = np.cumsum([len(r) for r in rows])
        idx = np.array([x for r in rows for x in r], np.int32)
        cols = [[] for _ in range(ncols)]
        for t, r in enumerate(rows):
            for q in r:
                cols[q].append(t)
        coff = np.zeros(ncols + 1, np.int32)
        coff[1:] = np.cumsum([len(c) for c in cols])
        cidx = np.array([x for c in cols for x in c], np.int32)
        return off, idx, coff, cidx

    zoff, zidx, qzoff, qzidx = csr(Z, n)
    _, _, qxoff, qxidx = csr(X, n)
    xhalf = np.array([len(r) // 2 for r in X], np.int32)
    return dict(n=n, nz=m, nx=m, zoff=zoff, zidx=zidx, qzoff=qzoff, qzidx=qzidx, qxoff=qxoff, qxidx=qxidx, xhalf=xhalf)


def dfs(C, kz, zlog, anchor, excl, W, fixed=1, nlim=10**12, sdepth=0, sid=0, smod=1):
    res = np.zeros(4, np.int64)
    supp = np.zeros(C['n'] + 1, np.int32)
    rv = _lib.dfs_cert(C['n'], C['nz'], C['zoff'], C['zidx'], C['qzoff'], C['qzidx'], C['nx'], C['qxoff'], C['qxidx'],
                       C['xhalf'], kz, zlog, anchor, excl, W, fixed, nlim, sdepth, sid, smod, res, supp)
    return rv, int(res[0]), int(res[1]), supp[:max(int(res[0]), 0)].copy()


def exact_distance(G, A, B, W, info=None, nlim=10**13):
    """certify that no X-logical of weight <= W exists (returns (None, nodes)) or return a lighter logical.
    Two anchors: (L,0); then (R,0) with the whole left block excluded."""
    if info is None:
        info = analyze(G, A, B, iters=0)
    C = checks(G, A, B)
    n, m = C['n'], G.m
    tot = 0
    for anchor, excl in ((0, np.zeros(n, np.int8)), (m, np.r_[np.ones(m, np.int8), np.zeros(m, np.int8)])):
        rv, w, nodes, supp = dfs(C, info['kz'], info['zlog'], anchor, excl, W, fixed=1, nlim=nlim)
        tot += nodes
        if rv == -1:
            return 'aborted', tot
        if rv == 1:
            return (w, supp), tot
    return None, tot


def aut_elements(G, cap=300000):
    """all elements of the group generated by G.aut_generators() (as permutations), or None if larger than cap"""
    gens = [np.asarray(g, np.int32) for g in G.aut_generators()]
    ident = np.arange(G.m, dtype=np.int32)
    seen = {ident.tobytes(): ident}
    frontier = [ident]
    while frontier:
        nf = []
        for p in frontier:
            for g in gens:
                q = g[p]
                key = q.tobytes()
                if key not in seen:
                    seen[key] = q
                    nf.append(q)
                    if len(seen) > cap:
                        return None
        frontier = nf
    return list(seen.values())


def code_symmetries(G, A, B, auts):
    """sigma in Aut(G) with sigma(A), sigma(B) translates of A, B (type 'keep') or of B, A (type 'swap').
    Each gives a code automorphism (with block translations; 'swap' also exchanges the blocks)."""
    def tclass(S):
        return {tuple(sorted(int(G.add[s, G.neg[t]]) for s in S)) for t in S}
    TA, TB = tclass(A), tclass(B)
    keep = swap = 0
    for s in auts:
        sA = tuple(sorted(int(G.add[s[a], G.neg[s[A[0]]]]) for a in A))
        sB = tuple(sorted(int(G.add[s[b], G.neg[s[B[0]]]]) for b in B))
        if sA in TA and sB in TB:
            keep += 1
        if sA in TB and sB in TA:
            swap += 1
    return keep, swap


def generated_subgroup_size(G, gens):
    """order of the subgroup of G generated by the given elements"""
    H = {0}
    frontier = [0]
    gens = [int(g) for g in gens if g != 0]
    while frontier:
        nf = []
        for h in frontier:
            for g in gens:
                x = int(G.add[h, g])
                if x not in H:
                    H.add(x)
                    nf.append(x)
        frontier = nf
    return len(H)


def is_connected_code(G, A, B):
    """A, B normalized to contain 0: the code is a disjoint union of [G:H] copies when A u B generate H < G"""
    return generated_subgroup_size(G, list(A) + list(B)) == G.m
