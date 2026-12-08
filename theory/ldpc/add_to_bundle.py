"""Add a certified census code to pub/qldpc/codes.json in a two-generator form Z_l x Z_m (CRT of the prime-power
factors), re-derive k and a weight-d witness on that form. Usage: add_to_bundle.py '<json {qs, A, B, d, x, y}>'
where x and y list the indices of the census factors that make up each generator (y may be empty)."""
import sys, os, json
from math import prod
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze
from controls import BB


def crt(res, mods):
    M = prod(mods); x = 0
    for r, m in zip(res, mods):
        Mi = M // m; x += r * Mi * pow(Mi, -1, m)
    return x % M if mods else 0


spec = json.loads(sys.argv[1])
G = Group(tuple(spec['qs']))
xs, ys = spec['x'], spec.get('y', [])
l = prod(spec['qs'][i] for i in xs); m = prod(spec['qs'][i] for i in ys) if ys else 1
conv = lambda e: (crt([int(G.coords[e][i]) for i in xs], [spec['qs'][i] for i in xs]),
                  crt([int(G.coords[e][i]) for i in ys], [spec['qs'][i] for i in ys]) if ys else 0)
A = [conv(e) for e in spec['A']]; B = [conv(e) for e in spec['B']]
H = BB(l, m); Ai = [H.el(*a) for a in A]; Bi = [H.el(*b) for b in B]
r = None
for s in range(300):
    r = analyze(H, Ai, Bi, iters=5000, seed=4000 + s)
    if r['dub'] == spec['d']:
        break
assert r['dub'] == spec['d'], r['dub']


def mono(a, b):
    if (a, b) == (0, 0):
        return '1'
    t = ('x' if a == 1 else f'x^{a}') if a else ''
    if b:
        t += ('y' if b == 1 else f'y^{b}')
    return t


fmt = lambda S: ' + '.join(mono(a, b) for a, b in S)
grp = f'Z{l}' + (f' x Z{m}' if m > 1 else '')
name = f"n{2 * l * m}_k{r['k']}_d{spec['d']}"
poly = f"A = {fmt(A)}, B = {fmt(B)}" + (f" (x^{l} = y^{m} = 1)" if m > 1 else '')
D = json.load(open('pub/qldpc/codes.json'))
D['codes'] = [c for c in D['codes'] if c['name'] != name]
D['codes'].append(dict(name=name, n=2 * l * m, k=r['k'], d=spec['d'], group=grp, orders=[l] + ([m] if m > 1 else []),
                       A=[list(a)[:1 + (m > 1)] for a in A], B=[list(b)[:1 + (m > 1)] for b in B],
                       polynomials=poly, witness=[int(q) for q in r['best']]))
D['codes'].sort(key=lambda c: (c['n'], c['k']))
json.dump(D, open('pub/qldpc/codes.json', 'w'), indent=1)
print(name, grp, poly)
