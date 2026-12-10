"""Markdown table of the bundled weight-8 records, built from the data rather than by hand.

Columns: code, group, A and B (polynomials as in pub/qldpc/codes.json), kd^2/n, the board's w <= 8 threshold
(best d of a board code with n' <= n, k' >= k), the nearest board code that matches or beats it (smallest n with
k' >= k, d' >= d), and the exact-search effort (nodes of the final C / numba searches from logs/ldpc/cert_open.jsonl).
Usage: w8_table.py [--provisional n,k ...] > table.md
"""
import sys, os, json, re, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SUP = str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹')
SUB = str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉')


def pretty_poly(p):
    p = p[:p.index(' (')] if ' (' in p else p
    return re.sub(r'\^(\d+)', lambda m: m.group(1).translate(SUP), p)


def pretty_group(orders):
    return ' × '.join('Z' + str(q).translate(SUB) for q in orders)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--provisional', nargs='*', default=[])
    o = ap.parse_args()
    prov = {tuple(int(t) for t in s.split(',')) for s in o.provisional}
    codes = [c for c in json.load(open(os.path.join(ROOT, 'pub/qldpc/codes.json')))['codes'] if c['check_weight'] == 8]
    board = [r for r in json.load(open(os.path.join(ROOT, 'logs/ldpc/board_20261208.json')))['rc'] if r['w'] <= 8]
    cert = {}
    for line in open(os.path.join(ROOT, 'logs/ldpc/cert_open.jsonl')):
        r = json.loads(line)
        if r.get('record') and r.get('d_exact'):
            cert[(tuple(r['qs']), tuple(r['A']), tuple(r['B']))] = r
    print('| code | group | A, B | kd²/n | board needs d > | nearest board code (w ≤ 8) | final search nodes C / numba |')
    print('|---|---|---|---|---|---|---|')
    for c in sorted(codes, key=lambda c: (c['n'], c['k'])):
        n, k, d = c['n'], c['k'], c['d']
        G = Group(tuple(c['orders']))
        idx = {tuple(G.coords[e]): e for e in range(G.m)}
        A = tuple(sorted(idx[tuple(v)] for v in c['A']))
        B = tuple(sorted(idx[tuple(v)] for v in c['B']))
        r = None
        for (qs, a, b), rec in cert.items():
            if list(qs) == list(c['orders']) and tuple(sorted(a)) == A and tuple(sorted(b)) == B:
                r = rec
        nodes = '—'
        if r:
            c_nodes = [s['nodes'] for s in r['steps'] if s['engine'] == 'C' and s.get('none')]
            n_nodes = [s['nodes'] for s in r['steps'] if s['engine'] == 'numba' and s.get('none')]
            brute = any(s['engine'] == 'bruteforce_xcheck' and s.get('none') for s in r['steps'])
            if c_nodes and n_nodes:
                nodes = f'{c_nodes[-1]:.1e} / {n_nodes[-1]:.1e}'.replace('e+0', 'e+')
            elif c_nodes and brute:
                nodes = f'{c_nodes[-1]} / brute force (k > 62)'
        T = max([b['d'] for b in board if b['n'] <= n and b['k'] >= k] or [0])
        dom = sorted([b for b in board if b['k'] >= k and b['d'] >= d], key=lambda b: (b['n'], -b['k'], -b['d']))
        near = f"[[{dom[0]['n']},{dom[0]['k']},{dom[0]['d']}]]" if dom else 'none'
        tag = ' (provisional)' if (n, k) in prov else ''
        print(f"| [[{n},{k},{d}]]{tag} | {pretty_group(c['orders'])} | {pretty_poly(c['polynomials'])} | "
              f"{k * d * d / n + 1e-9:.1f} | {T} | {near} | {nodes} |")


if __name__ == '__main__':
    main()
