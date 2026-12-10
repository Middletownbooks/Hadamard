"""Pass 2: tighten upper bounds and certify exact distances for the (n, k, d) Pareto frontier of the census.

Loop: frontier from current values (certified d where known, else upper bound); for each uncertified frontier cell
take its best code, refine the bound with more random information sets, then run the exact search at W = ub - 1
(split over worker processes). No logical found -> d = ub certified for that code, hence the cell maximum (every other
code in the cell has ub <= this). A lighter logical found -> lower that code's ub and repeat.
Results are appended to logs/ldpc/certified_w6.jsonl (restart-safe).
"""
import sys, os, json, time, argparse
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze, checks, dfs, set_bound_mode
from frontier import load, pareto
from xcheck import is_x_logical

_G = {}


def grp(qs):
    qs = tuple(qs)
    if qs not in _G:
        _G[qs] = Group(qs)
    return _G[qs]


def _cert_part(args):
    qs, A, B, W, anchor, left_excl, sdepth, sid, smod, nlim = args[:10]
    set_bound_mode(args[10] if len(args) > 10 else 0)
    G = grp(qs)
    info = analyze(G, A, B, iters=0)
    C = checks(G, A, B)
    n, m = C['n'], G.m
    excl = np.zeros(n, np.int8)
    if left_excl:
        excl[:m] = 1
    rv, w, nodes, supp = dfs(C, info['kz'], info['zlog'], anchor, excl, W, fixed=1, nlim=nlim, sdepth=sdepth, sid=sid, smod=smod)
    return rv, w, nodes, supp.tolist()


def _ckpt_key(qs, A, B, W, anchor, left, sdepth, i, smod, bound):
    return json.dumps(['C', list(qs), list(A), list(B), W, anchor, left, sdepth, i, smod, bound])


def _ckpt_load(ckpt):
    done = {}
    if ckpt and os.path.exists(ckpt):
        for line in open(ckpt):
            try:
                r = json.loads(line)
            except ValueError:
                continue                     # a line cut short by a container restart
            done[r['key']] = r
    return done


def certify(pool, qs, A, B, W, smod=48, sdepth=3, nlim=10**14, bound=0, ckpt=None):
    """True if no X-logical of weight <= W (complete), else (w, support) of a lighter logical; nodes; seconds.
    With ckpt (a jsonl path), each finished split part is recorded there and reused on a rerun, so a container restart
    loses at most the parts in progress."""
    G = grp(qs)
    m = G.m
    t = time.time()
    tot = 0
    done = _ckpt_load(ckpt)
    out = open(ckpt, 'a') if ckpt else None
    for anchor, left in ((0, False), (m, True)):
        found = None
        jobs = []
        for i in range(smod):
            key = _ckpt_key(qs, A, B, W, anchor, left, sdepth, i, smod, bound)
            if key in done:
                r = done[key]
                tot += r['nodes']
                if r['rv'] == 1 and found is None:
                    found = (r['w'], r['supp'])
            else:
                jobs.append((qs, A, B, W, anchor, left, sdepth, i, smod, nlim, bound))
        if found:
            return found, tot, time.time() - t
        for (rv, w, nodes, supp), job in zip(pool.imap(_cert_part, jobs), jobs):
            tot += nodes
            if rv == -1:
                raise RuntimeError('aborted')
            if out:
                key = _ckpt_key(qs, A, B, W, anchor, left, sdepth, job[7], smod, bound)
                out.write(json.dumps(dict(key=key, rv=int(rv), w=int(w), nodes=int(nodes),
                                          supp=[int(x) for x in supp] if rv == 1 else None)) + '\n')
                out.flush()
            if rv == 1 and found is None:
                found = (w, supp)
        if found:
            return found, tot, time.time() - t
    return True, tot, time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--census', default='logs/ldpc/census_w6.jsonl')
    ap.add_argument('--out', default='logs/ldpc/certified_w6.jsonl')
    ap.add_argument('--nmax', type=int, default=400)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--refine_iters', type=int, default=3000)
    ap.add_argument('--dmax', type=int, default=99, help='skip exact search for cells with ub above this (report as ub)')
    o = ap.parse_args()
    codes = [c for c in load(o.census) if c['n'] <= o.nmax]
    cells = {}
    for i, c in enumerate(codes):
        c['id'] = i
        cells.setdefault((c['n'], c['k']), []).append(c)
    cert = {}      # (n,k) -> certified d
    ubs = {c['id']: c['d'] for c in codes}
    done_codes = {}
    if os.path.exists(o.out):
        for line in open(o.out):
            r = json.loads(line)
            key = (r['n'], r['k'])
            if r['status'] == 'certified':
                cert[key] = r['d']
            for cid, u in r.get('ub_updates', {}).items():
                ubs[int(cid)] = min(ubs[int(cid)], u)
    pool = Pool(o.workers)
    f = open(o.out, 'a')
    while True:
        val = {}
        for key, cl in cells.items():
            val[key] = cert[key] if key in cert else max(ubs[c['id']] for c in cl)
        F = pareto(val)
        todo = [(n, k, d) for (n, k, d) in F if (n, k) not in cert and d <= o.dmax]
        if not todo:
            break
        todo.sort(key=lambda x: (x[2], x[0]))     # cheapest first
        n, k, _ = todo[0]
        cl = sorted(cells[(n, k)], key=lambda c: -ubs[c['id']])
        c = cl[0]
        G = grp(c['qs'])
        t = time.time()
        info = analyze(G, c['A'], c['B'], iters=o.refine_iters, seed=99 + c['id'])
        upd = {}
        if info['dub'] < ubs[c['id']]:
            assert is_x_logical(G, c['A'], c['B'], info['best'])
            ubs[c['id']] = info['dub']
            upd[c['id']] = info['dub']
        ub = ubs[c['id']]
        if ub < max(ubs[x['id']] for x in cl):
            f.write(json.dumps(dict(n=n, k=k, status='refined', ub_updates=upd)) + '\n'); f.flush()
            continue
        res, nodes, secs = certify(pool, c['qs'], c['A'], c['B'], ub - 1)
        if res is True:
            cert[(n, k)] = ub
            rec = dict(n=n, k=k, d=ub, status='certified', group=c['group'], qs=c['qs'], A=c['A'], B=c['B'],
                       witness=info['best'].tolist() if info['dub'] == ub else None, nodes=nodes,
                       secs=round(secs + time.time() - t, 1), ub_updates=upd)
            if rec['witness'] is None:   # bound came from the census pass; regenerate a witness
                for s in range(1, 50):
                    i2 = analyze(G, c['A'], c['B'], iters=2000, seed=1000 * s + c['id'])
                    if i2['dub'] == ub:
                        rec['witness'] = i2['best'].tolist()
                        break
            assert rec['witness'] is not None and is_x_logical(G, c['A'], c['B'], rec['witness'])
        else:
            w, supp = res
            assert is_x_logical(G, c['A'], c['B'], supp) and w < ub
            ubs[c['id']] = w
            upd[c['id']] = w
            rec = dict(n=n, k=k, status='lighter_found', ub_updates=upd, nodes=nodes, secs=round(secs, 1))
        f.write(json.dumps(rec) + '\n'); f.flush()
        print(json.dumps({x: rec[x] for x in rec if x not in ('witness',)}), flush=True)
    print('frontier:')
    for (n, k, d) in F:
        tag = 'exact' if (n, k) in cert else 'ub'
        print(f'[[{n},{k},{d}]] {tag}')


if __name__ == '__main__':
    main()
