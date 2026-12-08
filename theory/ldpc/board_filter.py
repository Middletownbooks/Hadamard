"""Staged filter of ALL census codes against the board (unrestricted, w <= 6).

Stage s: every code whose current upper bound is not dominated (n' <= n, k' >= k, d' >= ub) by a board code is
re-run with ITERS[s] random information sets; bounds only go down and every lowered bound is witness-checked.
Survivors of the last stage are the only codes that can be new frontier points; they go to exact certification.
Disconnected codes (A u B generate a proper subgroup: disjoint copies of a smaller code) are reported separately.
"""
import sys, os, json, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze, is_connected_code
from frontier import load
from board_compare import board_points

ITERS = [150, 1500, 15000, 60000]
_G = {}


def grp(qs):
    qs = tuple(qs)
    if qs not in _G:
        _G[qs] = Group(qs)
    return _G[qs]


def refine(args):
    qs, A, B, iters, sd = args
    r = analyze(grp(qs), A, B, iters=iters, seed=sd)
    return r['dub'], r['best'].tolist()


def dominated(n, k, d, board):
    Bn, Bk, Bd = board
    return bool(np.any((Bn <= n) & (Bk >= k) & (Bd >= d)))


if __name__ == '__main__':
    census = sys.argv[1] if len(sys.argv) > 1 else 'logs/ldpc/census_w6.jsonl'
    bp = board_points('logs/ldpc/board_20261208.json')
    board = tuple(np.array([b[i] for b in bp]) for i in range(3))
    codes = load(census)
    live = [c for c in codes if not dominated(c['n'], c['k'], c['d'], board)]
    print(len(codes), 'codes;', len(live), 'not dominated by the board on their census upper bound', flush=True)
    disc = [c for c in live if not is_connected_code(grp(c['qs']), c['A'], c['B'])]
    live = [c for c in live if is_connected_code(grp(c['qs']), c['A'], c['B'])]
    print(len(disc), 'of them are disjoint copies of smaller codes (set aside);', len(live), 'connected', flush=True)
    log = open('logs/ldpc/board_filter.jsonl', 'w')
    with Pool(4) as P:
        for s, it in enumerate(ITERS):
            t = time.time()
            out = P.map(refine, [(c['qs'], c['A'], c['B'], it, 1000 * s + i) for i, c in enumerate(live)], chunksize=1)
            nxt = []
            for c, (ub, w) in zip(live, out):
                c['d'] = min(c['d'], ub)
                if not dominated(c['n'], c['k'], c['d'], board):
                    c['witness'] = w
                    nxt.append(c)
            live = nxt
            print(f'stage {s} ({it} iters): {len(live)} survive, {time.time()-t:.0f}s', flush=True)
            log.write(json.dumps(dict(stage=s, iters=it, survivors=[{x: c[x] for x in ('n', 'k', 'd', 'group', 'qs', 'A', 'B')} for c in live])) + '\n')
            log.flush()
            if not live:
                break
    for c in live:
        print(f"[[{c['n']},{c['k']},<={c['d']}]] {c['group']} A={c['A']} B={c['B']}")
    json.dump(dict(survivors=[{x: c[x] for x in ('n', 'k', 'd', 'group', 'qs', 'A', 'B', 'witness')} for c in live],
                   disconnected=[{x: c[x] for x in ('n', 'k', 'd', 'group', 'qs', 'A', 'B')} for c in disc]),
              open('logs/ldpc/board_filter_result.json', 'w'))
