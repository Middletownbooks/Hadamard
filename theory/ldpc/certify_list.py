"""Exact certification of listed codes: no X-logical of weight <= ub-1, plus an independently checked witness of
weight ub (so d = ub exactly). Usage: certify_list.py '<json list of {qs, A, B, ub}>' [workers] [out]"""
import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze
from xcheck import is_x_logical, k_of
from certify_frontier import certify

if __name__ == '__main__':
    spec = json.loads(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    out = open(sys.argv[3] if len(sys.argv) > 3 else 'logs/ldpc/certified_candidates.jsonl', 'a')
    with Pool(workers) as P:
        for c in spec:
            G = Group(tuple(c['qs']))
            wit = None
            for s in range(40):
                r = analyze(G, c['A'], c['B'], iters=5000, seed=31337 + s)
                if r['dub'] == c['ub']:
                    wit = r['best'].tolist()
                    break
                if r['dub'] < c['ub']:
                    c['ub'] = r['dub']
            ok_w = wit is not None and len(wit) == c['ub'] and is_x_logical(G, c['A'], c['B'], wit)
            res, nodes, secs = certify(P, c['qs'], c['A'], c['B'], c['ub'] - 1)
            rec = dict(n=2 * G.m, k=r['k'], k_independent=k_of(G, c['A'], c['B']), group=G.name(), qs=c['qs'],
                       A=c['A'], B=c['B'], ub=c['ub'], witness_ok=ok_w, witness=wit,
                       none_below=(res is True), nodes=nodes, secs=round(secs, 1))
            if res is not True:
                rec['lighter'] = dict(w=res[0], ok=is_x_logical(G, c['A'], c['B'], res[1]), support=res[1])
            rec['d_exact'] = c['ub'] if (res is True and ok_w) else None
            out.write(json.dumps(rec) + '\n'); out.flush()
            print(json.dumps({x: rec[x] for x in rec if x not in ('witness',)}), flush=True)
