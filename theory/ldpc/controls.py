"""Positive controls: the Bravyi et al. bivariate bicycle codes (G = Z_l x Z_m written in prime-power factors)."""
import sys, time, json
import numpy as np
sys.path.insert(0, 'theory/ldpc')
from qlib import Group, analyze, exact_distance


def bb_group(l, m):
    from qlib import factorint
    qs = sorted([p ** e for p, e in factorint(l).items()] + [p ** e for p, e in factorint(m).items()])
    G = Group(tuple(qs))
    # map x^a y^b to an element: CRT coordinates of (a mod l, b mod m)
    def el(a, b):
        c = []
        for q in G.qs:
            # each q divides l or m (by construction); assign factors of l first, then of m
            c.append(None)
        return c
    return G


class BB:
    """explicit Z_l x Z_m with two cyclic coordinates (non-prime-power factors allowed for the code itself)."""
    def __init__(self, l, m):
        self.l, self.m_ = l, m
        self.qs = (l, m)
        self.m = l * m
        self.coords = np.array(np.unravel_index(np.arange(self.m), (l, m))).T
        C = self.coords
        self.add = np.ravel_multi_index(tuple(np.moveaxis((C[:, None, :] + C[None, :, :]) % (l, m), -1, 0)), (l, m)).astype(np.int32)
        self.neg = np.ravel_multi_index(tuple(np.moveaxis((-C) % (l, m), -1, 0)), (l, m)).astype(np.int32)

    def el(self, a, b):
        return (a % self.l) * self.m_ + (b % self.m_)


X = lambda a: (a, 0)
Y = lambda b: (0, b)
codes = [
    ('[[72,12,6]]', 6, 6, [X(3), Y(1), Y(2)], [Y(3), X(1), X(2)], 6),
    ('[[90,8,10]]', 15, 3, [X(9), Y(1), Y(2)], [(0, 0), X(2), X(7)], 10),
    ('[[108,8,10]]', 9, 6, [X(3), Y(1), Y(2)], [Y(3), X(1), X(2)], 10),
    ('[[144,12,12]]', 12, 6, [X(3), Y(1), Y(2)], [Y(3), X(1), X(2)], 12),
    ('[[288,12,18]]', 12, 12, [X(3), Y(2), Y(7)], [Y(3), X(1), X(2)], 18),
    ('[[360,12,24]]', 30, 6, [X(9), Y(1), Y(2)], [Y(3), X(25), X(26)], 24),
    ('[[756,16,34]]', 21, 18, [X(3), Y(10), Y(17)], [Y(5), X(3), X(19)], 34),
]
if __name__ == '__main__':
    which = sys.argv[1:] or [c[0] for c in codes]
    exact_upto = 300
    for name, l, mm, A, B, d in codes:
        if name not in which:
            continue
        G = BB(l, mm)
        Ai = [G.el(*a) for a in A]
        Bi = [G.el(*b) for b in B]
        t = time.time()
        iters = 2000 if G.m * 2 <= 300 else 20000
        info = analyze(G, Ai, Bi, iters=iters, seed=7)
        t_isd = time.time() - t
        rec = dict(code=name, n=2 * G.m, k=info['k'], kz=info['kz'], isd_iters=iters, dub=info['dub'], t_isd=round(t_isd, 1))
        if 2 * G.m <= exact_upto:
            t = time.time()
            r, nodes = exact_distance(G, Ai, Bi, info['dub'] - 1, info)
            rec.update(exact_W=info['dub'] - 1, exact_result='none' if r is None else str(r if r == 'aborted' else r[0]),
                       nodes=nodes, t_exact=round(time.time() - t, 1))
        rec['published_d'] = d
        print(json.dumps(rec), flush=True)
