"""Certify the open candidates of the board filter (fractional-cover bound, both engines).

Per cell (codes sorted by upper bound): take the best code; C engine at W = ub - 1. None found -> d = ub (a weight-ub
witness is regenerated and checked independently), then the independent numba engine at the same W (4-way split).
A lighter logical of weight w lowers ub to w (checked independently); if w <= T (the board threshold) the code is no
record and the next code of the cell is tried; otherwise the search repeats at W = w - 1.
A cell with "lb": true is run in lower-bound mode: both engines at W = T only; no logical of weight <= T proves the
code a record with T + 1 <= d <= (weight of a checked witness), written as d_lb, d_ub.
Usage: cert_open.py '<json list of cells: {"cell": [n,k], "T": T, "codes": [{qs, A, B, ub}, ...]}>' [max_codes_per_cell]
Appends one line per code to logs/ldpc/cert_open.jsonl.
"""
import sys, os, json, time, subprocess
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze
from xcheck import is_x_logical
from certify_frontier import certify

HERE = os.path.dirname(os.path.abspath(__file__))


CKPT = 'logs/ldpc/cert_parts.jsonl'      # finished split parts of both engines, reused after a container restart


def numba_check(c, W, parts=4):
    done = {}
    if os.path.exists(CKPT):
        for line in open(CKPT):
            try:
                r = json.loads(line)
            except ValueError:
                continue
            done[r['key']] = r
    keys = [json.dumps(['numba', c['qs'], c['A'], c['B'], W, i, parts]) for i in range(parts)]
    todo = [i for i in range(parts) if keys[i] not in done]
    procs = {i: subprocess.Popen([sys.executable, os.path.join(HERE, 'dfs_numba.py'),
                                  json.dumps(dict(qs=c['qs'], A=c['A'], B=c['B'], W=W, sid=i, smod=parts, frac=1))],
                                 stdout=subprocess.PIPE, text=True) for i in todo}
    outs = {}
    with open(CKPT, 'a') as f:
        for i, p in procs.items():
            o = json.loads(p.communicate()[0])
            outs[i] = o
            f.write(json.dumps(dict(key=keys[i], no_logical_le_W=o['no_logical_le_W'], nodes=o['nodes'],
                                    secs=o['secs'])) + '\n')
            f.flush()
    for i in range(parts):
        if i not in outs:
            outs[i] = done[keys[i]]
    vals = [outs[i] for i in range(parts)]
    return all(o['no_logical_le_W'] for o in vals), sum(o['nodes'] for o in vals), max(o['secs'] for o in vals)


def witness(G, c, ub):
    for s in range(200):
        r = analyze(G, c['A'], c['B'], iters=5000, seed=77 + s)
        if r['dub'] <= ub:
            return r['dub'], r['best'].tolist()
    return None, None


if __name__ == '__main__':
    cells = json.loads(sys.argv[1])
    maxc = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    log = open('logs/ldpc/cert_open.jsonl', 'a')
    with Pool(4) as P:
        for cell in cells:
            T = cell['T']
            for c in sorted(cell['codes'], key=lambda x: -x['ub'])[:maxc]:
                G = Group(tuple(c['qs']))
                rec = dict(cell=cell['cell'], n=2 * G.m, k=analyze(G, c['A'], c['B'], iters=-1)['k'], group=G.name(),
                           qs=c['qs'], A=c['A'], B=c['B'], ub_start=c['ub'], T=T, steps=[])
                ub = c['ub']
                certified = False
                if cell.get('lb'):
                    # lower-bound mode: prove d > T (record) without pinning d exactly; d lies in [T+1, witness weight]
                    res, nodes, secs = certify(P, c['qs'], c['A'], c['B'], T, bound=1, ckpt=CKPT)
                    step = dict(engine='C', W=T, nodes=nodes, secs=round(secs, 1))
                    if res is True:
                        step['none'] = True
                        rec['steps'].append(step)
                        ok, nodes, secs = numba_check(c, T)
                        rec['steps'].append(dict(engine='numba', W=T, none=ok, nodes=nodes, secs=secs))
                        wd, wit = witness(G, c, ub)
                        rec['witness_ok'] = wd is not None and is_x_logical(G, c['A'], c['B'], wit)
                        rec['witness'] = wit
                        rec['d_lb'], rec['d_ub'] = T + 1, (wd if rec['witness_ok'] else ub)
                        if rec['d_lb'] == rec['d_ub'] and rec['witness_ok']:
                            rec['d_exact'] = rec['d_ub']
                        rec['ub_final'] = rec['d_ub']
                        rec['record'] = bool(ok)
                    else:
                        w, supp = res
                        step.update(none=False, lighter=w, lighter_ok=is_x_logical(G, c['A'], c['B'], supp))
                        rec['steps'].append(step)
                        rec['ub_final'] = w
                        rec['record'] = False
                    log.write(json.dumps(rec) + '\n'); log.flush()
                    print(json.dumps({x: rec[x] for x in rec if x != 'witness'}), flush=True)
                    if rec['record']:
                        break
                    continue
                while ub > T:
                    res, nodes, secs = certify(P, c['qs'], c['A'], c['B'], ub - 1, bound=1, ckpt=CKPT)
                    step = dict(engine='C', W=ub - 1, nodes=nodes, secs=round(secs, 1))
                    if res is True:
                        step['none'] = True
                        rec['steps'].append(step)
                        certified = True
                        break
                    w, supp = res
                    step.update(none=False, lighter=w, lighter_ok=is_x_logical(G, c['A'], c['B'], supp))
                    rec['steps'].append(step)
                    ub = w
                    print(json.dumps(rec), flush=True)
                rec['ub_final'] = ub
                if certified:
                    wd, wit = witness(G, c, ub)
                    rec['witness_ok'] = wd == ub and is_x_logical(G, c['A'], c['B'], wit)
                    rec['witness'] = wit
                    ok, nodes, secs = numba_check(c, ub - 1)
                    rec['steps'].append(dict(engine='numba', W=ub - 1, none=ok, nodes=nodes, secs=secs))
                    rec['d_exact'] = ub if (ok and rec['witness_ok']) else None
                    rec['record'] = bool(rec['d_exact'] and rec['d_exact'] > T)
                else:
                    rec['record'] = False
                log.write(json.dumps(rec) + '\n'); log.flush()
                print(json.dumps({x: rec[x] for x in rec if x != 'witness'}), flush=True)
                if rec['record']:
                    break
