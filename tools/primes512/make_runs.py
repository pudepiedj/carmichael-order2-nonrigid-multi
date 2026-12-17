#!/usr/bin/env python3
"""Pack the forced-p searches into data/searches/cn2_forced_p_runs.jsonl.gz.

Each search fixes a prime p and a modulus D with p^2 - 1 | D and p not dividing D, takes
63 primes q not dividing D with q^2 - 1 | D (the pool, written by ladderp.py as
"D 63 q1 ... q63"), and lists every subset S of the pool with p * prod(S) == 1 (mod D),
found by ../div57/mitm7.c ("./mitm7 p 31 32 32 < pool > sol"). Each such p * prod(S) is
a rigid Carmichael number of order 2 divisible by p.

One JSON object per search: p, D, pool (the 63 primes, in the order mitm7 read them),
count, and masks: for each solution, the bits i with pool[i] in S, as a hex string,
sorted. Usage: make_runs.py RAWDIR... where each RAWDIR holds pool_<tag>.txt and
sol_<tag>.txt.
"""
import glob, gzip, json, os, sys

runs = []
for d in sys.argv[1:]:
    for pool_path in sorted(glob.glob(os.path.join(d, 'pool_*.txt'))):
        tag = pool_path[len(os.path.join(d, 'pool_')):-4]
        D, k, *pool = map(int, open(pool_path).read().split())
        assert k == len(pool) == 63
        idx = {q: i for i, q in enumerate(pool)}
        masks, p = [], None
        for line in open(os.path.join(d, f'sol_{tag}.txt')):
            if line.startswith('SOL'):
                f, *qs = map(int, line.split()[1:])
                assert p in (None, f)
                p = f
                masks.append(sum(1 << idx[q] for q in qs))
        masks = sorted(set(masks))
        runs.append({'p': p, 'D': str(D), 'pool': pool, 'count': len(masks),
                     'masks': [format(m, 'x') for m in masks]})
runs.sort(key=lambda r: (r['p'], int(r['D'])))
with gzip.open('data/searches/cn2_forced_p_runs.jsonl.gz', 'wt') as out:
    for r in runs:
        out.write(json.dumps(r, separators=(',', ':')) + '\n')
print(len(runs), 'searches,', sum(r['count'] for r in runs), 'solutions')
