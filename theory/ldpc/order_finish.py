"""Exact hook distance (no node limit) for the screen survivors of order_search.py.
Usage: order_finish.py '<json spec>' kind [workers]  (reads the latest matching line of logs/ldpc/order_search.jsonl)"""
import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group
from hooks import hook_distance

_S = None


def init(s):
    global _S
    _S = s


def run(order):
    spec, kind = _S
    G = Group(tuple(spec['qs']))
    t = time.time()
    r, nodes = hook_distance(G, spec['A'], spec['B'], kind, order, spec['d'] - 1)
    return order, r, nodes, round(time.time() - t, 1)


if __name__ == '__main__':
    spec = json.loads(sys.argv[1]); kind = sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    rec = None
    for line in open('logs/ldpc/order_search.jsonl'):
        r = json.loads(line)
        if r['name'] == spec['name'] and r['kind'] == kind:
            rec = r
    orders = [tuple(o) for o in rec['survivor_orders']]
    with Pool(workers, initializer=init, initargs=((spec, kind),)) as P:
        for order, r, nodes, secs in P.imap_unordered(run, orders):
            out = dict(name=spec['name'], kind=kind, order=list(order), d_hook=(spec['d'] if r is None else r),
                       exact=(r is None), nodes=nodes, secs=secs)
            print(json.dumps(out), flush=True)
            open('logs/ldpc/order_finish.jsonl', 'a').write(json.dumps(out) + '\n')
