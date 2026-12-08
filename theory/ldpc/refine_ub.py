"""Heavy random-information-set refinement of upper bounds for selected codes; every bound is witness-checked."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze
from xcheck import is_x_logical

if __name__ == '__main__':
    spec = json.loads(sys.argv[1])          # list of [qs, A, B]
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    for qs, A, B in spec:
        G = Group(tuple(qs))
        best = None
        t = time.time()
        for s in range(seeds):
            r = analyze(G, A, B, iters=iters, seed=7919 * (s + 1))
            if best is None or r['dub'] < best['dub']:
                best = r
        ok = is_x_logical(G, A, B, best['best']) and len(best['best']) == best['dub']
        print(json.dumps(dict(qs=qs, A=A, B=B, n=2 * G.m, k=best['k'], ub=best['dub'], witness_ok=ok,
                              witness=best['best'].tolist(), iters=iters * seeds, secs=round(time.time() - t, 1))), flush=True)
