"""Census of weight-6 two-block abelian group-algebra codes (A, B weight 3 each) over every abelian G, |G| = m.

Equivalences used (each gives a code with the same n, k, d):
  * translation of A and of B separately (A -> A + s, B -> B + t);
  * a common group automorphism sigma (A, B) -> (sigma A, sigma B);
  * the swap (A, B) -> (B, A).
k > 0 filter: F2[G] = F2[G_2] (x) F2[G_odd] with F2[G_2] local, so (A, B) generate a proper ideal iff the images of A
and B in F2[G_odd] have a common zero, i.e. a nontrivial character class (2-cyclotomic class) on which both vanish.
That is exactly "k > 0" since k = 2 dim F2[G]/(A, B). Validated by brute force in census.py --validate.

Usage: python3 theory/ldpc/census.py MLO MHI [--iters N] [--workers W] [--out FILE]
"""
import sys, os, json, time, argparse
from math import gcd
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, abelian_types, analyze, factorint
import galois

GF2 = galois.GF(2)


def ord2(o):
    r, x = 1, 2 % o
    while x != 1:
        x = x * 2 % o
        r += 1
    return r


_ptab = {}


def _mulmod(x, y, f, r):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x >> r & 1:
            x ^= f
    return z


def _powmod(x, e, f, r):
    z = 1
    while e:
        if e & 1:
            z = _mulmod(z, x, f, r)
        x = _mulmod(x, x, f, r)
        e >>= 1
    return z


def power_table(o):
    """P[t] = zeta_o^t (integer bit-polynomial) in F_{2^r} = F_2[x]/(f), r = ord_o(2), zeta_o of exact order o"""
    if o in _ptab:
        return _ptab[o]
    r = ord2(o)
    f = int(galois.irreducible_poly(2, r, method='random'))
    rng = np.random.default_rng(o)
    N = (1 << r) - 1
    while True:
        y = int.from_bytes(rng.bytes((r + 7) // 8), 'little') & N
        if y == 0:
            continue
        z = _powmod(y, N // o, f, r)
        if z != 1 and all(_powmod(z, o // p, f, r) != 1 for p in factorint(o)):
            break
    P = [1]
    for t in range(1, o):
        P.append(_mulmod(P[-1], z, f, r))
    assert _mulmod(P[-1], z, f, r) == 1
    _ptab[o] = np.array(P, dtype=object) if r > 62 else np.array(P, dtype=np.uint64)
    return _ptab[o]


def char_classes(G):
    """nontrivial 2-cyclotomic classes of characters of G_odd; for each: (order o, exponent map t'(g) for all g in G)"""
    odd = [i for i, q in enumerate(G.qs) if q % 2 == 1]
    if not odd:
        return []
    qo = [G.qs[i] for i in odd]
    e = int(np.lcm.reduce(qo))
    Codd = G.coords[:, odd]
    js = np.array(np.unravel_index(np.arange(int(np.prod(qo))), qo)).T.reshape(-1, len(qo))
    seen = set()
    out = []
    for j in js:
        tj = tuple(int(x) for x in j)
        if tj in seen or not any(tj):
            continue
        cls = []
        cur = tj
        while cur not in cls:
            cls.append(cur)
            cur = tuple(int(2 * x % q) for x, q in zip(cur, qo))
        seen.update(cls)
        # exponent t(g) = sum_i g_i j_i (e / q_i) mod e ; order o of the character
        t = (Codd * (np.array(tj) * (e // np.array(qo)))).sum(1) % e
        o = e // gcd(e, *[int(x) for x in np.unique(t)]) if np.any(t) else 1
        o = int(o)
        tp = (t // (e // o)) % o
        out.append((o, tp.astype(np.int64)))
    return out


def zero_masks(G, a, b, classes):
    """mask bits (two uint64 words) of classes on which {0, a, b} vanishes; a, b arrays of element indices"""
    M = np.zeros((len(a), 2), np.uint64)
    for c, (o, tp) in enumerate(classes):
        P = power_table(o)
        if P.dtype == object:
            z = np.array([P[0] ^ P[x] ^ P[y] for x, y in zip(tp[a], tp[b])], dtype=object) == 0
        else:
            z = (P[0] ^ P[tp[a]] ^ P[tp[b]]) == 0
        M[z, c // 64] |= np.uint64(1) << np.uint64(c % 64)
    return M


def orbits(N, moves):
    lab = np.arange(N)
    while True:
        old = lab.copy()
        for mv in moves:
            np.minimum.at(lab, mv, lab.copy())
            lab = np.minimum(lab, lab[mv])
        while True:
            l2 = lab[lab]
            if np.array_equal(l2, lab):
                break
            lab = l2
        if np.array_equal(lab, old):
            return lab


def setup(G):
    """normalized 3-sets {0,a,b}, a < b nonzero; Aff-orbit labels; translation-class canonical flags; masks"""
    m = G.m
    a, b = np.triu_indices(m, 1)
    keep = a > 0
    a, b = a[keep], b[keep]
    N = len(a)
    pos = -np.ones((m, m), np.int64)
    pos[a, b] = np.arange(N)
    pos[b, a] = np.arange(N)
    neg, add = G.neg, G.add
    t1 = pos[neg[a], add[b, neg[a]]]      # translate by -a: {0, -a, b-a}
    t2 = pos[neg[b], add[a, neg[b]]]      # translate by -b: {0, -b, a-b}
    assert (t1 >= 0).all() and (t2 >= 0).all()
    tl = np.minimum(np.arange(N), np.minimum(t1, t2))
    moves = [t1, t2] + [pos[s[a], s[b]] for s in G.aut_generators()]
    lab = orbits(N, moves)
    classes = char_classes(G)
    masks = zero_masks(G, a, b, classes) if classes else np.zeros((N, 2), np.uint64)
    return dict(a=a, b=b, N=N, lab=lab, tcanon=(tl == np.arange(N)), masks=masks, nclasses=len(classes))


def run_group(G, iters, seed0=12345, log=None):
    S = setup(G)
    a, b, lab, masks = S['a'], S['b'], S['lab'], S['masks']
    reps = np.unique(lab)
    res = []
    npairs = 0
    t0 = time.time()
    for r in reps:
        mA = masks[r]
        if not (mA[0] or mA[1]):
            continue
        sel = np.nonzero(S['tcanon'] & (lab >= r) & (((masks[:, 0] & mA[0]) | (masks[:, 1] & mA[1])) != 0))[0]
        A = [0, int(a[r]), int(b[r])]
        for s in sel:
            B = [0, int(a[s]), int(b[s])]
            npairs += 1
            info = analyze(G, A, B, iters=iters, seed=seed0 + npairs)
            if info['k'] > 0:
                res.append((A, B, info['k'], info['dub']))
    return dict(m=G.m, group=G.name(), qs=list(G.qs), N3=S['N'], orbitsA=len(reps), nclasses=S['nclasses'],
                pairs=npairs, kpos=len(res), secs=round(time.time() - t0, 1), codes=res)


def validate(mmax=24):
    """brute force: every (A, B) with k > 0 must pass the mask filter; every pass must have k > 0"""
    from xcheck import k_of
    bad = 0
    tested = 0
    for m in range(3, mmax + 1):
        for qs in abelian_types(m):
            G = Group(qs)
            S = setup(G)
            a, b, masks = S['a'], S['b'], S['masks']
            rng = np.random.default_rng(m)
            idx = rng.choice(S['N'], size=(min(400, S['N'] ** 2), 2))
            for i, j in idx:
                A = [0, int(a[i]), int(b[i])]
                B = [0, int(a[j]), int(b[j])]
                k = analyze(G, A, B, iters=-1)['k']
                filt = bool((masks[i] & masks[j]).any())
                tested += 1
                if (k > 0) != filt:
                    bad += 1
                    print('MISMATCH', G.name(), A, B, k, filt)
                if tested % 997 == 0 and m <= 16:
                    assert k == k_of(G, A, B)
    print('validate: tested', tested, 'mismatches', bad)
    return bad


def _worker(args):
    qs, iters = args
    return run_group(Group(qs), iters)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mlo', type=int, nargs='?')
    ap.add_argument('mhi', type=int, nargs='?')
    ap.add_argument('--iters', type=int, default=60)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--out', default='logs/ldpc/census_w6.jsonl')
    ap.add_argument('--validate', action='store_true')
    o = ap.parse_args()
    if o.validate:
        sys.exit(1 if validate() else 0)
    done = set()
    if os.path.exists(o.out):
        for line in open(o.out):
            try:
                r = json.loads(line)
                done.add(tuple(r['qs']))
            except Exception:
                pass
    jobs = []
    for m in range(o.mlo, o.mhi + 1):
        for qs in abelian_types(m):
            if tuple(qs) in done:
                continue
            if all(q % 2 == 0 for q in qs):
                continue   # 2-groups: weight-3 A never vanishes on the only character, k = 0
            jobs.append((tuple(qs), o.iters))
    jobs.sort(key=lambda j: -int(np.prod(j[0])))   # big groups first for load balance
    from multiprocessing import Pool
    with Pool(o.workers) as P, open(o.out, 'a') as f:
        for r in P.imap_unordered(_worker, jobs):
            f.write(json.dumps(r) + '\n')
            f.flush()
            print(r['group'], 'm', r['m'], 'orbitsA', r['orbitsA'], 'pairs', r['pairs'], 'k>0', r['kpos'], f"{r['secs']}s", flush=True)
