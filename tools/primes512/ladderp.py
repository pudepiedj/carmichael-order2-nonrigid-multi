"""Pick a generator D for a rigid Carmichael number of order 2 divisible by a prime p.

p is a rigid prime of n exactly when p^2 - 1 divides D and p does not, so every prime
factor of p^2 - 1 divides n - 1 and cannot be a prime of n. Over the divisors D of
BASE * (p^2 - 1) with p^2 - 1 | D and D < 2^63, compute the pool
P(D) = {q prime : q does not divide D, q^2 - 1 | D}; it must contain p. Choose the D
with at least 64 pool primes that minimises log2 phi(D): the forced meet-in-the-middle
search (../mitm7 p 31 32) then expects about 2^(63 - log2 phi(D)) solutions.
Writes pool_<p>.txt: "D 63 q1 ... q63", the 63 smallest pool primes other than p.
With --least, only pool primes q > p are allowed, so p is the smallest prime of every
solution; the file is then pool_<p>_least.txt.
Usage: python3 ladderp.py p [--least]
"""
import itertools, sys
from math import log2, prod
import numpy as np
from sympy import isprime, factorint, totient

p = int(sys.argv[1])
LEAST = '--least' in sys.argv[2:]
NEED = factorint(p * p - 1)
BASE = {2: 9, 3: 5, 5: 2, 7: 2, 11: 1, 13: 1, 17: 1, 19: 1, 23: 1, 29: 1, 31: 1,
        37: 1, 41: 1, 43: 1, 47: 1, 53: 1}
for r, e in NEED.items():
    BASE[r] = max(BASE.get(r, 0), e)
assert p not in BASE
PS = sorted(BASE)
B = prod(r ** e for r, e in BASE.items())

cands = []
for es in itertools.product(*[range(BASE[r] + 1) for r in PS]):
    q = prod(r ** e for r, e in zip(PS, es)) + 1
    if q >= 5 and isprime(q) and B % (q * q - 1) == 0:
        cands.append(q)
if LEAST:
    cands = [q for q in cands if q >= p]
cands.sort()
req = np.array([[factorint(q * q - 1).get(r, 0) for r in PS] for q in cands], dtype=np.int8)
where = np.array([PS.index(q) if q in BASE else -1 for q in cands])

best = None
for es in itertools.product(*[range(NEED.get(r, 0), BASE[r] + 1) for r in PS]):
    if sum(e * log2(r) for r, e in zip(PS, es)) > 63:
        continue
    ev = np.array(es, dtype=np.int8)
    ok = (req <= ev).all(axis=1) & ~((where >= 0) & (ev[np.maximum(where, 0)] > 0))
    if ok.sum() < 64:
        continue
    D = prod(r ** e for r, e in zip(PS, es))
    b = log2(totient(D))
    if best is None or b < best[0]:
        best = (b, D, [q for q, o in zip(cands, ok) if o])
b, D, pool = best
assert p in pool
others = [q for q in pool if q != p][:63]
open(f'pool_{p}{"_least" if LEAST else ""}.txt', 'w').write(f'{D} 63 ' + ' '.join(map(str, others)) + '\n')
print(f'p={p}: D={D} = {factorint(D)}, pool {len(pool)}, log2 phi {b:.1f}, '
      f'expected solutions 2^{63 - b:.1f}')
