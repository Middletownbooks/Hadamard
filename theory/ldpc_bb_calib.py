# Run from the repo root: python3 theory/ldpc_bb_calib.py
# Calibration: build Bravyi et al. BB codes with the repo's AbGroup indexing and GF(p) rank.
import sys, time, numpy as np
sys.path.insert(0, 'theory')
from abgroup import AbGroup, _rank_mod_p

def circ(G, monos):
    """matrix of left multiplication by sum of monomials x^a y^b in F2[Z_l x Z_m]"""
    M = np.zeros((G.n, G.n), dtype=np.int64)
    for (a, b) in monos:
        for g in range(G.n):
            M[G.idx(G.coords[g] + np.array([a, b])), g] ^= 1
    return M

def bb(l, m, A, B):
    G = AbGroup([('C', l), ('C', m)])   # cyclic components even when l, m are not prime powers (indexing only)
    Am, Bm = circ(G, A), circ(G, B)
    HX = np.hstack([Am, Bm]); HZ = np.hstack([Bm.T, Am.T])
    assert not ((HX @ HZ.T) % 2).any()
    t = time.time(); rx = _rank_mod_p(HX, 2); rz = _rank_mod_p(HZ, 2)
    return 2 * G.n, 2 * G.n - rx - rz, time.time() - t

X = lambda a: (a, 0); Y = lambda b: (0, b)
codes = {
    '[[72,12,6]]':   (6, 6,   [X(3), Y(1), Y(2)],   [Y(3), X(1), X(2)]),
    '[[90,8,10]]':   (15, 3,  [X(9), Y(1), Y(2)],   [(0, 0), X(2), X(7)]),
    '[[108,8,10]]':  (9, 6,   [X(3), Y(1), Y(2)],   [Y(3), X(1), X(2)]),
    '[[144,12,12]]': (12, 6,  [X(3), Y(1), Y(2)],   [Y(3), X(1), X(2)]),
    '[[288,12,18]]': (12, 12, [X(3), Y(2), Y(7)],   [Y(3), X(1), X(2)]),
    '[[360,12,24]]': (30, 6,  [X(9), Y(1), Y(2)],   [Y(3), X(25), X(26)]),
    '[[756,16,34]]': (21, 18, [X(3), Y(10), Y(17)], [Y(5), X(3), X(19)]),
}
for name, (l, m, A, B) in codes.items():
    n, k, dt = bb(l, m, A, B)
    print(f"{name:15s} l={l:2d} m={m:2d}  n={n} k={k}  rank time {dt:.1f}s")
