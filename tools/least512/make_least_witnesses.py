#!/usr/bin/env python3
"""Write data/cn2_least_witnesses_512.tsv (version 1.3).

Input: the smallest-prime table of the Lean repository (pudepiedj/Carmichael_Lean,
experiments/prime_coverage/cn2_least_witnesses_512.tsv), which holds, for each prime
5 <= p < 512, the smallest Carmichael number of order 2 with smallest prime factor p that we
know (18 December 2026), chosen from
  census    the certified census below 10^30 (b-file of A175531),
  nonrigid  the non-rigid dataset pudepiedj/carmichael-order2-nonrigid,
  div57     data/cn2_divisible_5_7.tsv of this repository,
  forced    data/searches/cn2_forced_p_runs.jsonl.gz of this repository (version 1.2),
  least     data/searches/cn2_least_runs.jsonl.gz of this repository (version 1.3).
The columns are those of data/cn2_prime_witnesses_512.tsv. The a-file
data/a175531_least512.txt is written by build_least_afile.py from the same input.
Usage: make_least_witnesses.py PATH/TO/cn2_least_witnesses_512.tsv
"""
import math, sys

SRC = {'C30': 'census', 'NR': 'nonrigid', 'NRM': 'div57', 'new': 'forced', 'least': 'least'}
lines = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
col = {h: i for i, h in enumerate(lines[0])}
with open('data/cn2_least_witnesses_512.tsv', 'w') as f:
    f.write('p\tlog10\tk\ttype_p\tsource\tn\tprimes\n')
    for r in lines[1:]:
        p, src, n = int(r[col['p']]), r[col['source']], int(r[col['n']])
        ps = sorted(map(int, r[col['primes']].split()))
        assert math.prod(ps) == n and min(ps) == p
        tp = [q for q in ps if (n - 1) % (q * q - 1)]
        f.write(f'{p}\t{math.log10(n):.3f}\t{len(ps)}\t{",".join(map(str, tp)) or "-"}\t{SRC[src]}\t{n}\t'
                f'{" ".join(map(str, ps))}\n')
print(len(lines) - 1, 'rows')
