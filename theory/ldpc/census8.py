"""Weight-8 (4+4) two-block abelian codes against the board's weight <= 8 cells.

Every 4+4 code has k >= 2 (both supports vanish on the trivial character), so there is no k > 0 filter and 2-groups
are included. A: one representative per affine class of 4-sets {0,b1,b2,b3}; B: translation classes in affine classes
not before A's (swap). Each code gets a random information-set search that stops as soon as a logical of weight
<= T(n, k) appears (T = best d of a board code with w <= 8, n' <= n, k' >= k). Survivors are written out.
Modes: exhaustive (every pair) or sample (random pairs for a time budget per group).
Usage: census8.py MLO MHI [--mode exhaustive|sample] [--budget SECONDS] [--groups K] [--workers W] [--nparts P]
--nparts P (exhaustive): split each group's A-classes round-robin into P parts, each written as its own record with
"part": [i, P], so an interrupted run loses at most the parts in progress. Records without "part" are whole groups.
"""
import sys, os, json, time, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, abelian_types, analyze, set_stop_at
from census import orbits
from census7 import threshold_table


def four_set_orbits(G):
    m = G.m
    i, j, k = np.meshgrid(np.arange(1, m), np.arange(1, m), np.arange(1, m), indexing='ij')
    sel = (i < j) & (j < k)
    b1, b2, b3 = i[sel], j[sel], k[sel]
    N = len(b1)
    pos = -np.ones((m, m, m), np.int32)
    pos[b1, b2, b3] = np.arange(N)

    def idx(x, y, z):
        s = np.sort(np.stack([x, y, z]), axis=0)
        return pos[s[0], s[1], s[2]]
    neg, add = G.neg, G.add
    moves = []
    for t, (u, v) in ((b1, (b2, b3)), (b2, (b1, b3)), (b3, (b1, b2))):
        moves.append(idx(neg[t], add[u, neg[t]], add[v, neg[t]]))
    tcanon = np.minimum(np.arange(N), np.minimum(moves[0], np.minimum(moves[1], moves[2]))) == np.arange(N)
    for s in G.aut_generators():
        moves.append(idx(s[b1], s[b2], s[b3]))
    lab = orbits(N, moves)
    return b1, b2, b3, lab, tcanon


def run_group(qs, mode, budget, iters, board, seed=0, part=None):
    G = Group(qs)
    if G.m < 5:
        return dict(m=G.m, group=G.name(), qs=list(qs), pairs=0, survivors=[], secs=0, mode=mode)
    b1, b2, b3, lab, tcanon = four_set_orbits(G)
    T = threshold_table(board, 2 * G.m)
    reps = np.unique(lab)
    all_reps = reps
    if part is not None:
        reps = reps[part[0]::part[1]]
    Bidx = np.nonzero(tcanon)[0]
    t0 = time.time()
    pairs = 0
    surv = []
    rng = np.random.default_rng(seed + G.m + (0 if part is None else 7919 * part[0]))

    def test(r, s):
        A = [0, int(b1[r]), int(b2[r]), int(b3[r])]
        B = [0, int(b1[s]), int(b2[s]), int(b3[s])]
        k = analyze(G, A, B, iters=-1)['k']
        if k <= 0:
            return
        thr = T(2 * G.m, k)
        set_stop_at(thr)
        res = analyze(G, A, B, iters=iters, seed=int(rng.integers(1 << 30)))
        if res['dub'] > thr:
            surv.append((A, B, k, res['dub'], thr))

    if mode == 'exhaustive':
        for r in reps:
            for s in Bidx[lab[Bidx] >= r]:
                pairs += 1
                test(r, s)
    else:
        while time.time() - t0 < budget:
            r = int(rng.choice(reps))
            cand = Bidx[lab[Bidx] >= r]
            for s in rng.choice(cand, size=min(64, len(cand)), replace=False):
                pairs += 1
                test(r, s)
    set_stop_at(0)
    out = dict(m=G.m, group=G.name(), qs=list(qs), mode=mode, pairs=pairs, A_orbits=len(all_reps), B_classes=int(len(Bidx)),
               space=int(sum(int((lab[Bidx] >= r).sum()) for r in reps)) if len(reps) < 5000 else None,
               survivors=surv, secs=round(time.time() - t0, 1))
    if part is not None:
        out['part'] = list(part)
    return out


def _w(args):
    return run_group(*args)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mlo', type=int); ap.add_argument('mhi', type=int)
    ap.add_argument('--mode', default='exhaustive')
    ap.add_argument('--budget', type=float, default=600)
    ap.add_argument('--groups', type=int, default=0, help='sample this many groups (0 = all)')
    ap.add_argument('--iters', type=int, default=300)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--board', default='logs/ldpc/board_20261208.json')
    ap.add_argument('--out', default='logs/ldpc/census_w8.jsonl')
    ap.add_argument('--nparts', type=int, default=1, help='exhaustive: split each group into this many saved parts')
    ap.add_argument('--parts', type=int, nargs='*', default=None, help='with --nparts: run only these part indices')
    o = ap.parse_args()
    done, parts_done = set(), set()
    if os.path.exists(o.out):
        for line in open(o.out):
            r = json.loads(line)
            if 'part' in r:
                parts_done.add((tuple(r['qs']), r['mode'], tuple(r['part'])))
            else:
                done.add((tuple(r['qs']), r['mode']))
    groups = [tuple(qs) for m in range(o.mlo, o.mhi + 1) for qs in abelian_types(m) if (tuple(qs), o.mode) not in done]
    if o.groups:
        rng = np.random.default_rng(2026)
        groups = [groups[i] for i in sorted(rng.choice(len(groups), size=min(o.groups, len(groups)), replace=False))]
    groups.sort(key=lambda q: -int(np.prod(q)))
    if o.nparts > 1 and o.mode == 'exhaustive':
        jobs = [(q, (i, o.nparts)) for q in groups for i in range(o.nparts)
                if (q, o.mode, (i, o.nparts)) not in parts_done and (o.parts is None or i in o.parts)]
    else:
        jobs = [(q, None) for q in groups]
    from multiprocessing import Pool
    with Pool(o.workers) as P, open(o.out, 'a') as f:
        for r in P.imap_unordered(_w, [(q, o.mode, o.budget, o.iters, o.board, 0, pt) for q, pt in jobs]):
            f.write(json.dumps(r) + '\n'); f.flush()
            tag = f" part {r['part'][0]}/{r['part'][1]}" if 'part' in r else ''
            print(r['group'] + tag, 'm', r['m'], r['mode'], 'pairs', r['pairs'], 'survivors', len(r['survivors']),
                  f"{r['secs']}s", flush=True)
