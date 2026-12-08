"""Search CNOT orders (per check type) for the largest exact hook distance.

Stage 1 (screen): for every permutation, search W = target-1 with a node limit; a lighter fault set found -> rejected
with its weight recorded; limit hit -> survivor. Stage 2: exact search for survivors (no node limit).
Usage: order_search.py '<json {name, qs, A, B, d}>' kind [nlim] [workers]   -> logs/ldpc/order_search.jsonl
"""
import sys, os, json, time, itertools
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group
from hooks import hook_distance

_ARGS = None


def screen(order):
    spec, kind, nlim = _ARGS
    G = Group(tuple(spec['qs']))
    r, nodes = hook_distance(G, spec['A'], spec['B'], kind, order, spec['d'] - 1, nlim=nlim)
    return order, r, nodes


def init(a):
    global _ARGS
    _ARGS = a


if __name__ == '__main__':
    spec = json.loads(sys.argv[1]); kind = sys.argv[2]
    nlim = int(float(sys.argv[3])) if len(sys.argv) > 3 else 2 * 10**6
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    perms = list(itertools.permutations(range(6)))
    t = time.time()
    with Pool(workers, initializer=init, initargs=((spec, kind, nlim),)) as P:
        res = P.map(screen, perms, chunksize=4)
    rej = {}
    surv = []
    for order, r, nodes in res:
        if r == 'aborted':
            surv.append(order)
        elif r is None:
            surv.append(order)   # complete search, no lighter fault set: exact d_hook = d
        else:
            rej[r] = rej.get(r, 0) + 1
    best_rejected = max(rej) if rej else None
    exact_full = [o for o, r, nodes in res if r is None]
    out = dict(name=spec['name'], kind=kind, nlim=nlim, perms=len(perms), rejected_by_weight=rej,
               survivors=len(surv), exact_d_orders=[list(o) for o in exact_full][:50], secs=round(time.time() - t, 1),
               survivor_orders=[list(o) for o in surv][:200])
    print(json.dumps({k: out[k] for k in out if k != 'survivor_orders'}), flush=True)
    open('logs/ldpc/order_search.jsonl', 'a').write(json.dumps(out) + '\n')
