"""Pool search for p = 503 with smallest prime 503 (pool primes q > 503 only).
503^2 - 1 = 2^4 3^2 7 251, so D carries 251 and no D < 2^63 has 64 pool primes above 503
(ladderp.py --least fails). Here D may reach 2^CAP and the pool may be searched with up to
USE primes by mitm7x (D split into two coprime factors below 2^63).
Objective: maximise min(|pool|, USE) - log2 phi(D), the log2 of the expected count.
Usage: python3 ladder503.py CAP USE
Copied from pudepiedj/Carmichael_Lean, experiments/prime_coverage/least/.
"""
import itertools, sys
from math import log2, prod
import numpy as np
from sympy import isprime, factorint, totient
p = 503; CAP = float(sys.argv[1]); USE = int(sys.argv[2])
NEED = factorint(p * p - 1)
BASE = {2: 9, 3: 5, 5: 2, 7: 2, 11: 1, 13: 1, 17: 1, 19: 1, 23: 1, 29: 1, 31: 1,
        37: 1, 41: 1, 43: 1, 47: 1, 53: 1, 251: 1}
for r, e in NEED.items():
    BASE[r] = max(BASE.get(r, 0), e)
PS = sorted(BASE); B = prod(r ** e for r, e in BASE.items())
cands = []
for es in itertools.product(*[range(BASE[r] + 1) for r in PS]):
    q = prod(r ** e for r, e in zip(PS, es)) + 1
    if q > p and isprime(q) and B % (q * q - 1) == 0:
        cands.append(q)
cands.sort()
req = np.array([[factorint(q * q - 1).get(r, 0) for r in PS] for q in cands], dtype=np.int8)
best = None
lp = np.array([log2(r) for r in PS])
for es in itertools.product(*[range(NEED.get(r, 0), BASE[r] + 1) for r in PS]):
    ev = np.array(es, dtype=np.int8)
    if float(ev @ lp) > CAP:
        continue
    ok = (req <= ev).all(axis=1)
    k = int(ok.sum())
    if k < 40:
        continue
    D = prod(r ** e for r, e in zip(PS, es))
    f = min(k, USE) - log2(totient(D))
    if best is None or f > best[0]:
        best = (f, D, [q for q, o in zip(cands, ok) if o])
f, D, pool = best
print(f'D={D} = {factorint(D)}, log2 D {log2(D):.1f}, pool {len(pool)}, '
      f'log2 phi {log2(totient(D)):.1f}, expected with {min(len(pool), USE)} primes: 2^{f:.1f}')
# split D into two coprime factors below 2^63, as balanced as possible
fs = [r ** e for r, e in factorint(D).items()]
best_split = None
for mask in range(1 << len(fs)):
    d1 = prod(x for i, x in enumerate(fs) if mask >> i & 1); d2 = D // d1
    if d1 < 2**63 and d2 < 2**63 and (best_split is None or max(d1, d2) < max(best_split)):
        best_split = (d1, d2)
use = pool[:USE]
open('pool_503_least_x.txt', 'w').write(f'{best_split[0]} {best_split[1]} {len(use)} ' + ' '.join(map(str, use)) + '\n')
print('split', best_split, 'primes written', len(use))
