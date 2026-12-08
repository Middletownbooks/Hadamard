"""Add a certified census code to pub/qldpc/codes.json using its census group G = Z_q1 x ... x Z_qr directly
(any number of generators). Re-derives k and a weight-d witness on that form.
Usage: add_to_bundle_general.py '<json {qs, A, B, d}>'"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group, analyze

spec = json.loads(sys.argv[1])
G = Group(tuple(spec['qs']))
r = None
for s in range(300):
    r = analyze(G, spec['A'], spec['B'], iters=5000, seed=7000 + s)
    if r['dub'] == spec['d']:
        break
assert r['dub'] == spec['d'], r['dub']
gens = 'xyzuvw'


def mono(v):
    t = ''.join((g if e == 1 else f'{g}^{e}') for g, e in zip(gens, v) if e)
    return t or '1'


A = [[int(x) for x in G.coords[e]] for e in spec['A']]
B = [[int(x) for x in G.coords[e]] for e in spec['B']]
name = f"n{2 * G.m}_k{r['k']}_d{spec['d']}"
poly = f"A = {' + '.join(mono(v) for v in A)}, B = {' + '.join(mono(v) for v in B)} (" + \
       ', '.join(f'{g}^{q} = 1' for g, q in zip(gens, spec['qs'])) + ')'
D = json.load(open('pub/qldpc/codes.json'))
D['codes'] = [c for c in D['codes'] if c['name'] != name]
D['codes'].append(dict(name=name, n=2 * G.m, k=r['k'], d=spec['d'], group=' x '.join(f'Z{q}' for q in spec['qs']),
                       orders=list(spec['qs']), A=A, B=B, polynomials=poly, witness=[int(q) for q in r['best']],
                       check_weight=len(A) + len(B)))
D['codes'].sort(key=lambda c: (c['n'], c['k']))
json.dump(D, open('pub/qldpc/codes.json', 'w'), indent=1)
print(name, poly)
