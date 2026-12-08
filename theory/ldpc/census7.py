"""Weight-7 (3+4) two-block abelian census against the board's weight <= 8 cells.

A: one representative per affine class of 3-sets {0,a,b} (as in census.py). B: every translation class of 4-sets
{0,b1,b2,b3}. k > 0 iff A and B share a zero on a nontrivial 2-cyclotomic character class of G_odd (A has odd weight,
so the trivial character never vanishes on it; 2-groups give k = 0). Each k > 0 code gets a random information-set
search that stops as soon as it finds a logical of weight <= T(n, k), the largest d of a board code with w <= 8,
n' <= n, k' >= k (such a code is dominated). Codes that survive the search budget are written out.
Usage: census7.py MLO MHI [--iters N] [--workers W]  -> logs/ldpc/census_w7.jsonl
"""
import sys, os, json, time, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, abelian_types, analyze, set_stop_at
from census import setup, char_classes, power_table


def four_sets(G, classes):
    m = G.m
    i, j, k = np.meshgrid(np.arange(1, m), np.arange(1, m), np.arange(1, m), indexing='ij')
    sel = (i < j) & (j < k)
    b1, b2, b3 = i[sel], j[sel], k[sel]
    N = len(b1)
    pos = -np.ones((m, m, m), np.int32)
    def put(x, y, z, val):
        s = np.sort(np.stack([x, y, z]), axis=0)
        pos[s[0], s[1], s[2]] = val
    put(b1, b2, b3, np.arange(N))
    neg, add = G.neg, G.add
    canon = np.arange(N)
    for t in (b1, b2, b3):   # translate by -t: {0, b1, b2, b3} - t
        others = [x for x in (b1, b2, b3) if x is not t]
        x = neg[t]; y = add[others[0], neg[t]]; z = add[others[1], neg[t]]
        s = np.sort(np.stack([x, y, z]), axis=0)
        canon = np.minimum(canon, pos[s[0], s[1], s[2]])
    M = np.zeros((N, 2), np.uint64)
    for c, (o, tp) in enumerate(classes):
        P = power_table(o)
        if P.dtype == object:
            z = np.array([P[0] ^ P[u] ^ P[v] ^ P[w] for u, v, w in zip(tp[b1], tp[b2], tp[b3])], dtype=object) == 0
        else:
            z = (P[0] ^ P[tp[b1]] ^ P[tp[b2]] ^ P[tp[b3]]) == 0
        M[z, c // 64] |= np.uint64(1) << np.uint64(c % 64)
    keep = canon == np.arange(N)
    return b1[keep], b2[keep], b3[keep], M[keep]


def threshold_table(board_path, nmax, wmax=8):
    B = json.load(open(board_path))
    rc = [r for r in B['rc'] if r['w'] <= wmax and r['n'] <= nmax]
    T = {}
    def f(n, k):
        if (n, k) not in T:
            T[(n, k)] = max([r['d'] for r in rc if r['n'] <= n and r['k'] >= k] or [0])
        return T[(n, k)]
    return f


def run_group(qs, iters, board):
    G = Group(qs)
    S = setup(G)
    classes = char_classes(G)
    if not classes:
        return dict(m=G.m, group=G.name(), qs=list(qs), pairs=0, kpos=0, survivors=[], secs=0)
    b1, b2, b3, MB = four_sets(G, classes)
    if len(b1) == 0:
        return dict(m=G.m, group=G.name(), qs=list(qs), pairs=0, kpos=0, survivors=[], secs=0)
    a, b, lab, MA = S['a'], S['b'], S['lab'], S['masks']
    T = threshold_table(board, 2 * G.m)
    t0 = time.time()
    pairs = kpos = 0
    surv = []
    for r in np.unique(lab):
        mA = MA[r]
        if not (mA[0] or mA[1]):
            continue
        A = [0, int(a[r]), int(b[r])]
        sel = np.nonzero(((MB[:, 0] & mA[0]) | (MB[:, 1] & mA[1])) != 0)[0]
        for s in sel:
            B = [0, int(b1[s]), int(b2[s]), int(b3[s])]
            pairs += 1
            k = analyze(G, A, B, iters=-1)['k']
            if k <= 0:
                continue
            kpos += 1
            thr = T(2 * G.m, k)
            set_stop_at(thr)
            res = analyze(G, A, B, iters=iters, seed=pairs)
            if res['dub'] > thr:
                surv.append((A, B, k, res['dub'], thr))
    set_stop_at(0)
    return dict(m=G.m, group=G.name(), qs=list(qs), pairs=pairs, kpos=kpos, survivors=surv, secs=round(time.time() - t0, 1))


def _w(args):
    return run_group(*args)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mlo', type=int); ap.add_argument('mhi', type=int)
    ap.add_argument('--iters', type=int, default=400)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--board', default='logs/ldpc/board_20261208.json')
    ap.add_argument('--out', default='logs/ldpc/census_w7.jsonl')
    o = ap.parse_args()
    done = set()
    if os.path.exists(o.out):
        for line in open(o.out):
            done.add(tuple(json.loads(line)['qs']))
    jobs = [(tuple(qs), o.iters, o.board) for m in range(o.mlo, o.mhi + 1) for qs in abelian_types(m)
            if not all(q % 2 == 0 for q in qs) and tuple(qs) not in done]
    jobs.sort(key=lambda j: -int(np.prod(j[0])))
    from multiprocessing import Pool
    with Pool(o.workers) as P, open(o.out, 'a') as f:
        for r in P.imap_unordered(_w, jobs):
            f.write(json.dumps(r) + '\n'); f.flush()
            print(r['group'], 'm', r['m'], 'pairs', r['pairs'], 'k>0', r['kpos'], 'survivors', len(r['survivors']), f"{r['secs']}s", flush=True)
