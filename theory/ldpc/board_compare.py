"""Compare census codes with the QEC Challenge board (unrestricted, weight <= 6 cell).

Board data: the JSON blobs embedded in https://qecchallenge.com/ (saved by board_fetch step to a local file).
A census point (n, k, d, w=6) is a candidate record only if no board code with w' <= 6 has n' <= n, k' >= k, d' >= d.
(Equal parameters count as dominated here: a tie adds nothing new.) Census d values may be upper bounds, which is safe:
a point whose upper bound is dominated is dominated.
"""
import json, sys
from frontier import load, best_per_nk, pareto


def board_points(path, wmax=6):
    B = json.load(open(path))
    return [(r['n'], r['k'], r['d'], r['w'], r['x'], r['slug']) for r in B['rc'] if r['w'] <= wmax]


def dominated(pt, board):
    n, k, d = pt
    hits = [b for b in board if b[0] <= n and b[1] >= k and b[2] >= d]
    return hits


if __name__ == '__main__':
    census = sys.argv[1] if len(sys.argv) > 1 else 'logs/ldpc/census_w6.jsonl'
    bpath = sys.argv[2] if len(sys.argv) > 2 else 'logs/ldpc/board_20261208.json'
    board = board_points(bpath)
    codes = load(census)
    best = best_per_nk(codes)
    F = pareto({key: c['d'] for key, c in best.items()})
    surv = []
    for (n, k, d) in F:
        h = dominated((n, k, d), board)
        if not h:
            surv.append((n, k, d))
    print(len(F), 'census Pareto points (upper bounds);', len(surv), 'not dominated or tied by a board code with w <= 6')
    for p in surv:
        c = best[(p[0], p[1])]
        print(f'[[{p[0]},{p[1]},{p[2]}]] {c["group"]} A={c["A"]} B={c["B"]}')
