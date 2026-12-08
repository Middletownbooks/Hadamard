"""Build the Pareto cells of census survivors for cert_open.py.

Survivors are (A, B, k, ub, T) tuples from census7/census8 jsonl files: codes whose random-search bound ub beat the
board threshold T. Steps:
  1. keep survivors with MLO <= m <= MHI that are connected (A u B generate G);
  2. a cell is (n, k) with its best ub; drop cells dominated (n' <= n, k' >= k, d' >= ub, not all equal) by another
     cell's bound or by a code already in pub/qldpc/codes.json (exact distances, any check weight <= WMAX);
  3. per cell, list up to TOP codes at the best ub, ordered by group then supports; T is raised to the best d of our
     own codes with n' <= n, k' >= k (a code at or below it would be dominated), T_board keeps the board value.
Dominance by another survivor's bound is provisional: if that cell fails certification, rebuild without it (--drop).
Usage: pareto_cells.py MLO MHI FILE... [--top 3] [--wmax 8] [--drop n,k ...] > cells.json
"""
import sys, os, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, is_connected_code

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mlo', type=int)
    ap.add_argument('mhi', type=int)
    ap.add_argument('files', nargs='+')
    ap.add_argument('--top', type=int, default=3)
    ap.add_argument('--wmax', type=int, default=8)
    ap.add_argument('--drop', nargs='*', default=[], help='cells n,k whose bound failed certification')
    o = ap.parse_args()
    drop = {tuple(int(t) for t in s.split(',')) for s in o.drop}

    best = {}   # (n, k) -> (ub, T, [codes])
    stats = dict(survivors=0, disconnected=0)
    for f in o.files:
        for line in open(f):
            r = json.loads(line)
            if not (o.mlo <= r['m'] <= o.mhi):
                continue
            G = None
            for A, B, k, ub, T in r['survivors']:
                stats['survivors'] += 1
                G = G or Group(tuple(r['qs']))
                if not is_connected_code(G, A, B):
                    stats['disconnected'] += 1
                    continue
                key = (2 * r['m'], k)
                if key in drop:
                    continue
                c = dict(qs=r['qs'], A=A, B=B, ub=ub)
                cur = best.get(key)
                if cur is None or ub > cur[0]:
                    best[key] = (ub, T, [c])
                elif ub == cur[0]:
                    cur[2].append(c)

    own = [(c['n'], c['k'], c['d']) for c in json.load(open(os.path.join(ROOT, 'pub/qldpc/codes.json')))['codes']
           if c['check_weight'] <= o.wmax]
    pts = [(n, k, v[0]) for (n, k), v in best.items()]
    cells = []
    for (n, k), (ub, T, codes) in sorted(best.items()):
        p = (n, k, ub)
        dom = [q for q in pts + own if q != p and q[0] <= n and q[1] >= k and q[2] >= ub]
        if dom:
            continue
        codes.sort(key=lambda c: (c['qs'], c['A'], c['B']))
        # effective threshold: a code must also beat our own exact codes (n' <= n, k' >= k), else it is dominated
        T_eff = max([T] + [q[2] for q in own if q[0] <= n and q[1] >= k])
        cells.append(dict(cell=[n, k], T=T_eff, T_board=T, codes=codes[:o.top], n_codes=len(codes)))
    stats['cells'] = len(best)
    stats['pareto'] = len(cells)
    print(json.dumps(stats), file=sys.stderr)
    for c in cells:
        print(c['cell'], 'T', c['T'], 'T_board', c['T_board'], 'ub', c['codes'][0]['ub'], 'codes', c['n_codes'], file=sys.stderr)
    print(json.dumps(cells))


if __name__ == '__main__':
    main()
