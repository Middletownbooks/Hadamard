"""Standalone check of the three codes in codes.json (Python 3 + numpy only).

For each code: builds H_X = [A | B] and H_Z = [B^T | A^T] over G = Z_o1 x ... x Z_or from the coordinate lists, checks
H_X H_Z^T = 0, computes k = n - rank H_X - rank H_Z over GF(2), and checks that the stored witness is an X-logical
of the stated weight (commutes with every Z-check and is not in the X-stabilizer row space). The lower bound d >= the
stated value rests on the exhaustive searches recorded in codes.json (two independent implementations).
Writes H_X and H_Z as 0/1 text files next to this script.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def rank2(M):
    M = M.copy() % 2
    r = 0
    for c in range(M.shape[1]):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0:
            continue
        p = r + p[0]
        M[[r, p]] = M[[p, r]]
        for i in np.nonzero(M[:, c])[0]:
            if i != r:
                M[i] ^= M[r]
        r += 1
        if r == M.shape[0]:
            break
    return r


def build(orders, A, B):
    orders = list(orders)
    N = int(np.prod(orders))
    coords = np.array(np.unravel_index(np.arange(N), orders)).T.reshape(N, len(orders))
    idx = lambda v: int(np.ravel_multi_index(tuple(int(x) % o for x, o in zip(v, orders)), orders))

    def mat(S, sign):
        M = np.zeros((N, N), np.uint8)
        for h in range(N):
            for s in S:
                M[h, idx(coords[h] + sign * np.array(s))] ^= 1
        return M
    HX = np.hstack([mat(A, 1), mat(B, 1)])
    HZ = np.hstack([mat(B, -1), mat(A, -1)])
    return HX, HZ


for c in json.load(open(os.path.join(HERE, 'codes.json')))['codes']:
    HX, HZ = build(c['orders'], c['A'], c['B'])
    n = HX.shape[1]
    css = not ((HX.astype(int) @ HZ.T.astype(int)) % 2).any()
    rX, rZ = rank2(HX), rank2(HZ)
    k = n - rX - rZ
    w = np.zeros(n, np.uint8)
    w[c['witness']] = 1
    commutes = not ((HZ.astype(int) @ w) % 2).any()
    logical = rank2(np.vstack([HX, w])) == rX + 1
    ok = (css and n == c['n'] and k == c['k'] and commutes and logical and int(w.sum()) == c['d'])
    tag = c['name']
    np.savetxt(os.path.join(HERE, f"{tag}_HX.txt"), HX, fmt='%d', delimiter='')
    np.savetxt(os.path.join(HERE, f"{tag}_HZ.txt"), HZ, fmt='%d', delimiter='')
    print(f"[[{n},{k},{c['d']}]] {c['group']}: H_X H_Z^T = 0: {css}, k {k}, witness weight {int(w.sum())} logical {logical} -> {'OK' if ok else 'FAIL'}")
