"""Tighten census bounds of candidate cells before exact certification.

At n >= 160 the census's 300-round random search overstates d by 1-3 for most candidates. For each chosen cell (n, k),
every connected survivor with census bound > T is re-searched with many more random information sets; the search
stops as soon as a logical of weight <= T appears (so failing codes are dropped cheaply). Codes still above T are
written in cert_open.py's cell format, best (refined) bound first.
T is the effective threshold of pareto_cells.py (board, raised by our own exact codes).
Usage: refine_cells.py MLO MHI FILE --cells n,k [n,k ...] [--iters 20000] [--workers 2] [--top 5] > cells.json
"""
import sys, os, json, argparse
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze, set_stop_at, is_connected_code
from xcheck import is_x_logical

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def refine(args):
    qs, A, B, T, iters = args
    G = Group(tuple(qs))
    set_stop_at(T)
    r = analyze(G, A, B, iters=iters, seed=104729)
    set_stop_at(0)
    ok = r['best'] is not None and is_x_logical(G, A, B, r['best'])
    return dict(qs=qs, A=A, B=B, ub=r['dub'], witness_ok=bool(ok))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mlo', type=int)
    ap.add_argument('mhi', type=int)
    ap.add_argument('file')
    ap.add_argument('--cells', nargs='+', required=True)
    ap.add_argument('--iters', type=int, default=20000)
    ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--top', type=int, default=5)
    o = ap.parse_args()
    want = {tuple(int(t) for t in s.split(',')) for s in o.cells}
    own = [(c['n'], c['k'], c['d']) for c in json.load(open(os.path.join(ROOT, 'pub/qldpc/codes.json')))['codes']]
    jobs, Tcell = [], {}
    for line in open(o.file):
        r = json.loads(line)
        if not (o.mlo <= r['m'] <= o.mhi):
            continue
        G = None
        for A, B, k, ub, T in r['survivors']:
            key = (2 * r['m'], k)
            if key not in want:
                continue
            G = G or Group(tuple(r['qs']))
            if not is_connected_code(G, A, B):
                continue
            Te = max([T] + [d for n2, k2, d in own if n2 <= key[0] and k2 >= k])
            if ub <= Te:
                continue
            Tcell[key] = (Te, T)
            jobs.append((key, (r['qs'], A, B, Te, o.iters)))
    print(json.dumps(dict(codes=len(jobs), cells=sorted(Tcell))), file=sys.stderr)
    with Pool(o.workers) as P:
        res = P.map(refine, [j[1] for j in jobs])
    cells = {}
    for (key, _), x in zip(jobs, res):
        if x['ub'] is not None and x['ub'] > Tcell[key][0] and x['witness_ok']:
            cells.setdefault(key, []).append(x)
    out = []
    for key in sorted(cells):
        cs = sorted(cells[key], key=lambda x: (-x['ub'], x['qs'], x['A'], x['B']))
        out.append(dict(cell=list(key), T=Tcell[key][0], T_board=Tcell[key][1], codes=cs[:o.top], n_codes=len(cs)))
        print(key, 'T', Tcell[key][0], 'refined bounds', [x['ub'] for x in cs[:10]], 'codes', len(cs), file=sys.stderr)
    for key in sorted(set(Tcell) - set(cells)):
        print(key, 'T', Tcell[key][0], 'no code survives refinement', file=sys.stderr)
    print(json.dumps(out))


if __name__ == '__main__':
    main()
