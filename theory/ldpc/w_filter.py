"""Refine weight-7/8 census survivors against the board (w <= 8): drop disconnected codes (disjoint copies of a smaller
code), then staged random-information-set searches that stop as soon as a logical of weight <= T(n, k) appears.
Usage: w7_filter.py  -> logs/ldpc/w7_filter_result.json"""
import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze, set_stop_at, is_connected_code
from xcheck import is_x_logical

STAGES = [3000, 30000]
_G = {}


def grp(qs):
    qs = tuple(qs)
    if qs not in _G:
        _G[qs] = Group(qs)
    return _G[qs]


def refine(args):
    qs, A, B, thr, iters, sd = args
    G = grp(qs)
    set_stop_at(thr)
    r = analyze(G, A, B, iters=iters, seed=sd)
    set_stop_at(0)
    ok = is_x_logical(G, A, B, r['best']) if r['best'] is not None and len(r['best']) else False
    return r['dub'], ok, r['best'].tolist() if r['best'] is not None else []


if __name__ == '__main__':
    surv = []
    import glob
    srcs = sys.argv[2:] if len(sys.argv) > 2 else ['logs/ldpc/census_w7.jsonl']
    for line in (l for f in srcs for l in open(f)):
        r = json.loads(line)
        for A, B, k, ub, thr in r['survivors']:
            surv.append(dict(qs=r['qs'], group=r['group'], n=2 * r['m'], A=A, B=B, k=k, ub=ub, T=thr))
    conn = [c for c in surv if is_connected_code(grp(c['qs']), c['A'], c['B'])]
    disc = [c for c in surv if c not in conn]
    print(len(surv), 'survivors;', len(disc), 'disconnected set aside;', len(conn), 'connected', flush=True)
    live = conn
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as P:
        for s, it in enumerate(STAGES):
            t = time.time()
            out = P.map(refine, [(c['qs'], c['A'], c['B'], c['T'], it, 500 + 31 * i + s) for i, c in enumerate(live)], chunksize=1)
            nxt = []
            for c, (ub, ok, w) in zip(live, out):
                assert ok, 'witness check failed'
                c['ub'] = min(c['ub'], ub)
                if c['ub'] > c['T']:
                    c['witness'] = w
                    nxt.append(c)
            live = nxt
            print(f'stage {s} ({it} rounds): {len(live)} survive, {time.time()-t:.0f}s', flush=True)
    json.dump(dict(survivors=live, disconnected=[{k: c[k] for k in ('n', 'k', 'ub', 'group', 'A', 'B')} for c in disc]),
              open(os.environ.get('W_FILTER_OUT', 'logs/ldpc/w7_filter_result.json'), 'w'))
    from collections import Counter
    print(Counter((c['n'], c['k'], c['ub'], c['T']) for c in live))
