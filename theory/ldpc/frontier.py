"""Pareto frontier of census codes on (n smaller, k larger, d larger) for fixed check weight.

A code is dominated if another has n' <= n, k' >= k, d' >= d with at least one strict.
Input: census JSONL (codes carry an upper bound dub) and optional certified table (JSON: key -> exact d).
"""
import json, sys
from collections import defaultdict


def load(path):
    codes = []
    for line in open(path):
        r = json.loads(line)
        for A, B, k, d in r['codes']:
            codes.append(dict(n=2 * r['m'], k=k, d=d, group=r['group'], qs=r['qs'], A=A, B=B))
    return codes


def best_per_nk(codes):
    best = {}
    for c in codes:
        key = (c['n'], c['k'])
        if key not in best or c['d'] > best[key]['d']:
            best[key] = c
    return best


def pareto(points):
    """points: dict (n,k) -> d ; returns set of non-dominated (n,k,d)"""
    pts = sorted(((n, k, d) for (n, k), d in points.items()))
    out = []
    for (n, k, d) in pts:
        dom = False
        for (n2, k2, d2) in pts:
            if (n2, k2, d2) != (n, k, d) and n2 <= n and k2 >= k and d2 >= d:
                dom = True
                break
        if not dom:
            out.append((n, k, d))
    return out


if __name__ == '__main__':
    codes = load(sys.argv[1] if len(sys.argv) > 1 else 'logs/ldpc/census_w6.jsonl')
    best = best_per_nk(codes)
    F = pareto({key: c['d'] for key, c in best.items()})
    print(len(codes), 'codes;', len(best), '(n,k) cells;', len(F), 'Pareto points (upper bounds)')
    for (n, k, d) in F:
        c = best[(n, k)]
        print(f"[[{n},{k},{d}]]  kd^2/n={k*d*d/n:6.2f}  {c['group']}  A={c['A']} B={c['B']}")
