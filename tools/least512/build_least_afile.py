"""Write the OEIS a-file for A175531: for each prime 5 <= p < 512, a term whose SMALLEST prime
factor is p, from cn2_least_witnesses_512.tsv. Each term is re-verified here from scratch
(standard library only): distinct primes (Miller-Rabin, deterministic below 3.3e24 and with 13
bases beyond), product = k, smallest factor p, and k == 1 or q (mod q^2 - 1) at every q | k,
with q - 1 | k - 1. Usage: python3 build_least_afile.py OUTFILE
Copied from pudepiedj/Carmichael_Lean, experiments/prime_coverage/, whose table it reads;
data/a175531_least512.txt is its output with least_afile_header.txt.
"""
import sys
from math import prod, log10
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
def is_prime(n):
    if n < 2: return False
    for b in BASES:
        if n % b == 0: return n == b
    d, s = n - 1, 0
    while d % 2 == 0: d, s = d // 2, s + 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
rows = [l.rstrip('\n').split('\t') for l in open('cn2_least_witnesses_512.tsv')]
hdr, rows = rows[0], rows[1:]
col = {h: i for i, h in enumerate(hdr)}
out, stats = [], []
for r in rows:
    p, k = int(r[col['p']]), int(r[col['n']])
    ps = list(map(int, r[col['primes']].split()))
    assert ps == sorted(ps) and len(set(ps)) == len(ps) and prod(ps) == k and ps[0] == p
    assert all(is_prime(q) for q in ps)
    typep = []
    for q in ps:
        assert (k - 1) % (q - 1) == 0
        m = k % (q * q - 1)
        assert m in (1, q % (q * q - 1)), (p, q)
        if m != 1: typep.append(q)
    out.append(f'{p} {k} {log10(k):.3f} {",".join(map(str, typep)) or "-"} {" ".join(map(str, ps))}')
    stats.append((p, k, len(ps), r[col['source']], int(r[col['known']]), typep))
small = [s for s in stats if s[1] < 10**30]
big = [s for s in stats if s[0] > 7]
print(len(out), 'terms verified; below 1e30:', len(small), [s[0] for s in small])
print('digits (p > 7):', min(len(str(s[1])) for s in big), max(len(str(s[1])) for s in big),
      '; factors:', min(s[2] for s in stats), max(s[2] for s in stats))
print('non-rigid:', [(s[0], s[5]) for s in stats if s[5]])
print('sources:', {src: [s[0] for s in stats if s[3] == src] for src in ('C30', 'NR', 'NRM', 'new')})
print('known min/median:', min(s[4] for s in stats), sorted(s[4] for s in stats)[len(stats)//2])
HEAD = open(sys.argv[2]).read() if len(sys.argv) > 2 else ''
with open(sys.argv[1], 'w') as f:
    f.write(HEAD)
    f.write('\n'.join(out) + '\n')
