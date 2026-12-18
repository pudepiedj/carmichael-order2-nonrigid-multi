#!/usr/bin/env python3
"""Pack the smallest-prime searches into data/searches/cn2_least_runs.jsonl.gz.

Each search fixes a prime p and a modulus D with p^2 - 1 | D and p not dividing D, and takes a
pool of primes q > p, not dividing D, with q^2 - 1 | D. It lists every subset S of the pool with
p * prod(S) == 1 (mod D). Each such p * prod(S) is a rigid Carmichael number of order 2 whose
smallest prime factor is p, since every pool prime exceeds p.

61 searches have D < 2^63 and 63 pool primes (pool from ../primes512/ladderp.py p --least, file
"D 63 q1 ... q63", searched by ../div57/mitm7.c: ./mitm7 p 30 33 threads < pool > sol).
The search for 503 has D = D1 * D2 ~ 2^65 with 68 pool primes (pool from ladder503.py, file
"D1 D2 68 q1 ... q68", searched by ../div57/mitm7x.c: ./mitm7x 503 32 36 threads < pool > sol).

One JSON object per search: p, D, D_parts ([D1, D2] for a split modulus, else absent), pool (in
the order the search read it), count, and masks: for each solution, the bits i with pool[i] in
S, as a hex string, sorted. Usage: make_least_runs.py RAWDIR, where RAWDIR holds
pool_<p>_least[_x].txt and sol_<p>_least.txt[.gz].
"""
import glob, gzip, json, os, re, sys

runs = []
d = sys.argv[1]
for pool_path in sorted(glob.glob(os.path.join(d, 'pool_*_least*.txt'))):
    p = int(re.search(r'pool_(\d+)_least', pool_path).group(1))
    t = list(map(int, open(pool_path).read().split()))
    if t[1] == len(t) - 2:
        D, parts, pool = t[0], None, t[2:]
    else:
        assert t[2] == len(t) - 3, pool_path
        D, parts, pool = t[0] * t[1], [str(t[0]), str(t[1])], t[3:]
    idx = {q: i for i, q in enumerate(pool)}
    sol = os.path.join(d, f'sol_{p}_least.txt')
    fh = gzip.open(sol + '.gz', 'rt') if os.path.exists(sol + '.gz') else open(sol)
    masks = []
    for line in fh:
        if line.startswith('SOL'):
            f, *qs = map(int, line.split()[1:])
            assert f == p, line
            masks.append(sum(1 << idx[q] for q in qs))
    masks = sorted(set(masks))
    r = {'p': p, 'D': str(D)}
    if parts:
        r['D_parts'] = parts
    r.update({'pool': pool, 'count': len(masks), 'masks': [format(m, 'x') for m in masks]})
    runs.append(r)
runs.sort(key=lambda r: r['p'])
with gzip.open('data/searches/cn2_least_runs.jsonl.gz', 'wt') as out:
    for r in runs:
        out.write(json.dumps(r, separators=(',', ':')) + '\n')
print(len(runs), 'searches,', sum(r['count'] for r in runs), 'solutions')
