"""Memory-experiment circuits for weight-6 two-block codes, and circuit-distance bounds with stim.

Schedule (translation invariant): each round measures all X-checks, then all Z-checks. X-check h has ancilla x_h and
data support (L, h+a), a in A and (R, h+b), b in B; Z-check h has ancilla z_h and support (L, h-b), (R, h-a). The six
CNOTs of every check are applied in a fixed order (x_order, z_order: permutations of the six support slots), so each
CNOT layer is a bijection between ancillas and data qubits and no qubit is touched twice in a layer.
Noise (uniform circuit-level, standard SD6-like): DEPOLARIZE2(p) after every CNOT, X/Z flip p after every reset and
before every measurement, DEPOLARIZE1(p) on the data once per round.
"""
import sys, os, itertools
import numpy as np
import stim
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xcheck import matrices
from sat_check import z_logicals


def supports(G, A, B):
    m = G.m
    X = [[int(G.add[h, a]) for a in A] + [m + int(G.add[h, b]) for b in B] for h in range(m)]
    Z = [[int(G.add[h, G.neg[b]]) for b in B] + [m + int(G.add[h, G.neg[a]]) for a in A] for h in range(m)]
    return X, Z


def logical_supports(G, A, B):
    HX, HZ = matrices(G, A, B)
    n = 2 * G.m
    Zl = z_logicals(HX, HZ, n)           # Z-type logicals: ker HX mod rowspace HZ
    Xl = z_logicals(HZ, HX, n)           # X-type logicals: ker HZ mod rowspace HX
    sup = lambda v: [q for q in range(n) if v >> q & 1]
    return [sup(v) for v in Xl], [sup(v) for v in Zl]


def build(G, A, B, basis='Z', rounds=3, p=1e-3, x_order=range(6), z_order=range(6), data_noise=True):
    m = G.m
    n = 2 * m
    X, Z = supports(G, A, B)
    Xl, Zl = logical_supports(G, A, B)
    data = list(range(n))
    xa = [n + h for h in range(m)]
    za = [n + m + h for h in range(m)]
    c = stim.Circuit()
    meas = 0
    if basis == 'Z':
        c.append('R', data); c.append('X_ERROR', data, p)
    else:
        c.append('RX', data); c.append('Z_ERROR', data, p)
    c.append('TICK')
    prev_x = prev_z = None
    for r in range(rounds):
        if data_noise and r > 0:
            c.append('DEPOLARIZE1', data, p)
        # X-checks
        c.append('RX', xa); c.append('Z_ERROR', xa, p); c.append('TICK')
        for j in x_order:
            pairs = []
            for h in range(m):
                pairs += [xa[h], X[h][j]]
            c.append('CX', pairs); c.append('DEPOLARIZE2', pairs, p); c.append('TICK')
        c.append('Z_ERROR', xa, p); c.append('MX', xa); c.append('TICK')
        mx = list(range(meas, meas + m)); meas += m
        # Z-checks
        c.append('R', za); c.append('X_ERROR', za, p); c.append('TICK')
        for j in z_order:
            pairs = []
            for h in range(m):
                pairs += [Z[h][j], za[h]]
            c.append('CX', pairs); c.append('DEPOLARIZE2', pairs, p); c.append('TICK')
        c.append('X_ERROR', za, p); c.append('M', za); c.append('TICK')
        mz = list(range(meas, meas + m)); meas += m
        # detectors
        for h in range(m):
            if basis == 'X' or prev_x is not None:
                tgt = [stim.target_rec(mx[h] - meas)] + ([stim.target_rec(prev_x[h] - meas)] if prev_x is not None else [])
                c.append('DETECTOR', tgt)
            if basis == 'Z' or prev_z is not None:
                tgt = [stim.target_rec(mz[h] - meas)] + ([stim.target_rec(prev_z[h] - meas)] if prev_z is not None else [])
                c.append('DETECTOR', tgt)
        prev_x, prev_z = mx, mz
    # final data readout
    if basis == 'Z':
        c.append('X_ERROR', data, p); c.append('M', data)
    else:
        c.append('Z_ERROR', data, p); c.append('MX', data)
    fd = list(range(meas, meas + n)); meas += n
    checks, prevm, logs = (Z, prev_z, Zl) if basis == 'Z' else (X, prev_x, Xl)
    for h in range(m):
        c.append('DETECTOR', [stim.target_rec(fd[q] - meas) for q in checks[h]] + [stim.target_rec(prevm[h] - meas)])
    for i, L in enumerate(logs):
        c.append('OBSERVABLE_INCLUDE', [stim.target_rec(fd[q] - meas) for q in L], i)
    return c


def dcirc_upper(circuit, det_cap=4, deg_cap=4):
    """stim's search for a low-weight undetectable logical error (an upper bound on the circuit distance)"""
    err = circuit.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=det_cap,
        dont_explore_edges_with_degree_above=deg_cap,
        dont_explore_edges_increasing_symptom_degree=False,
        canonicalize_circuit_errors=True)
    return len(err)


def dcirc_graphlike(circuit):
    """stim's shortest graphlike error: exact among errors that decompose into graphlike pieces (another upper bound)"""
    return len(circuit.shortest_graphlike_error(ignore_ungraphlike_errors=False, canonicalize_circuit_errors=True))
