"""Evaluate circuit-distance upper bounds for a code under a CNOT order, both bases. Appends JSON to a log.
Usage: circ_eval.py '<json {name, qs, A, B, rounds, x_order, z_order}>' [log]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Group
from circuits import build, dcirc_upper

spec = json.loads(sys.argv[1])
log = sys.argv[2] if len(sys.argv) > 2 else 'logs/ldpc/circuits.jsonl'
G = Group(tuple(spec['qs']))
out = dict(spec)
for basis in 'ZX':
    c = build(G, spec['A'], spec['B'], basis=basis, rounds=spec['rounds'], x_order=spec.get('x_order', range(6)), z_order=spec.get('z_order', range(6)))
    t = time.time()
    out[f'dcirc_{basis}'] = dcirc_upper(c)
    out[f'secs_{basis}'] = round(time.time() - t, 1)
    out['mechanisms'] = c.detector_error_model().num_errors
    out['qubits'] = c.num_qubits
print(json.dumps(out), flush=True)
open(log, 'a').write(json.dumps(out) + '\n')
