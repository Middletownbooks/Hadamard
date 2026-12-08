"""Independent checks (no shared code with qcode.c): GF(2) linear algebra with Python integers as bit rows."""
import numpy as np


def rows_to_ints(M):
    return [int(''.join('1' if x else '0' for x in r[::-1]), 2) for r in M]


def rank(ints):
    piv = {}
    r = 0
    for v in ints:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                r += 1
                break
    return r


def matrices(G, A, B):
    m = G.m
    n = 2 * m
    HX = np.zeros((m, n), np.uint8)
    HZ = np.zeros((m, n), np.uint8)
    for h in range(m):
        for a in A:
            HX[h, G.add[h, a]] ^= 1
            HZ[h, m + G.add[h, G.neg[a]]] ^= 1
        for b in B:
            HX[h, m + G.add[h, b]] ^= 1
            HZ[h, G.add[h, G.neg[b]]] ^= 1
    return HX, HZ


def is_x_logical(G, A, B, supp):
    """True iff the X-operator on supp commutes with all Z-checks and is not in the X-stabilizer group."""
    HX, HZ = matrices(G, A, B)
    c = np.zeros(2 * G.m, np.uint8)
    c[list(supp)] = 1
    if ((HZ.astype(int) @ c) % 2).any():
        return False
    rX = rank(rows_to_ints(HX))
    return rank(rows_to_ints(HX) + rows_to_ints(c[None, :])) == rX + 1


def k_of(G, A, B):
    HX, HZ = matrices(G, A, B)
    return 2 * G.m - rank(rows_to_ints(HX)) - rank(rows_to_ints(HZ))
