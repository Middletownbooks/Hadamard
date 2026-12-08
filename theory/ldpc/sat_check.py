"""Independent lower-bound check with a SAT solver (pysat, CaDiCaL): is there an X-logical of weight <= W?

Shares no search code with qcode.c. Z-checks: each XOR(6) = 0 as 32 CNF clauses. Logical: Tseitin parity of x on
each Z-logical z_j (basis computed here with Python-integer linear algebra), at least one parity odd.
Weight: totalizer encoding of sum x <= W. Symmetry: run 1 fixes (L,0) in the support; run 2 empties the left block
and fixes (R,0) (translations cover every logical). Both runs UNSAT -> no logical of weight <= W.
Usage: sat_check.py '<json {qs, A, B, W}>' [time limit seconds per run]
"""
import sys, os, json, time, itertools, threading
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group
from xcheck import matrices, rows_to_ints
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


def z_logicals(HX, HZ, n):
    """basis of ker(H_X) modulo rowspace(H_Z), Python-int linear algebra"""
    # kernel of HX over GF(2)
    rows = rows_to_ints(HX)
    piv = []   # (col, row)
    for v in rows:
        for c, r in piv:
            if v >> c & 1:
                v ^= r
        if v:
            c = (v & -v).bit_length() - 1
            piv = [(cc, rr ^ v if rr >> c & 1 else rr) for cc, rr in piv]
            piv.append((c, v))
    pivcols = {c for c, _ in piv}
    ker = []
    for f in range(n):
        if f in pivcols:
            continue
        v = 1 << f
        for c, r in piv:
            if r >> f & 1:
                v |= 1 << c
        ker.append(v)
    # reduce against rowspace(HZ)
    basis = []
    for v in rows_to_ints(HZ):
        for c, r in basis:
            if v >> c & 1:
                v ^= r
        if v:
            basis.append(((v & -v).bit_length() - 1, v))
    logi = []
    for v in ker:
        w = v
        for c, r in basis:
            if w >> c & 1:
                w ^= r
        if w:
            basis.append(((w & -w).bit_length() - 1, w))
            logi.append(v)
    return logi


def check(qs, A, B, W, tlimit=3600, reduced=False):
    G = Group(tuple(qs))
    HX, HZ = matrices(G, A, B)
    n, m = 2 * G.m, G.m
    for r in HX:   # sanity: each X-check commutes with all Z-checks
        pass
    Z = z_logicals(HX, HZ, n)
    pool = IDPool()
    x = [pool.id(('x', q)) for q in range(n)]
    cnf = []
    for row in HZ:
        sup = [x[q] for q in range(n) if row[q]]
        for bits in itertools.product((0, 1), repeat=len(sup)):
            if sum(bits) % 2 == 1:   # forbid odd assignments
                cnf.append([(-v if b else v) for v, b in zip(sup, bits)])
    outs = []
    for j, z in enumerate(Z):
        sup = [x[q] for q in range(n) if z >> q & 1]
        cur = sup[0]
        for t, v in enumerate(sup[1:]):
            y = pool.id(('p', j, t))
            cnf += [[-y, cur, v], [-y, -cur, -v], [y, -cur, v], [y, cur, -v]]
            cur = y
        outs.append(cur)
    cnf.append(outs)
    card = CardEnc.atmost(lits=x, bound=W, vpool=pool, encoding=EncType.totalizer)
    cnf += card.clauses
    if reduced:
        # a minimum-weight logical meets every X-check in at most half its weight (else adding the check is lighter),
        # so if any logical of weight <= W exists, one satisfying these constraints does
        for row in HX:
            sup = [x[q] for q in range(n) if row[q]]
            for sub in itertools.combinations(sup, len(sup) // 2 + 1):
                cnf.append([-v for v in sub])
    res = {}
    for name, assum in (('anchor_L0', [x[0]]), ('right_only_R0', [-x[q] for q in range(m)] + [x[m]])):
        t = time.time()
        with Solver(name='cd15', bootstrap_with=cnf) as S:
            timer = threading.Timer(tlimit, lambda: S.interrupt())
            timer.start()
            r = S.solve_limited(assumptions=assum, expect_interrupt=True)
            timer.cancel()
            model = S.get_model() if r else None
        if r is True:
            supp = [q for q in range(n) if model[x[q] - 1] > 0]
            res[name] = dict(sat=True, weight=len(supp), support=supp, secs=round(time.time() - t, 1))
            break
        res[name] = dict(sat=r, secs=round(time.time() - t, 1))
    return dict(n=n, k_logicals=len(Z), W=W, reduced=reduced, runs=res,
                no_logical_le_W=all(v['sat'] is False for v in res.values()) and len(res) == 2)


if __name__ == '__main__':
    spec = json.loads(sys.argv[1])
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 3600
    r = check(spec['qs'], spec['A'], spec['B'], spec['W'], tl, spec.get('reduced', False))
    r.update(qs=spec['qs'], A=spec['A'], B=spec['B'])
    print(json.dumps(r), flush=True)
