#!/usr/bin/env python3
"""Write data/cn2_prime_witnesses_512.tsv and the a-file data/a175531_primes512.txt.

Input: the witness list of the Lean repository (pudepiedj/Carmichael_Lean,
experiments/prime_coverage/cn2_witnesses_512.tsv: p, digits, source, n, primes), which
holds, for each prime 5 <= p < 512, the smallest Carmichael number of order 2 divisible
by p that we know (17 December 2026), chosen from
  census    the certified census below 10^30 (b-file of A175531),
  nonrigid  the non-rigid dataset pudepiedj/carmichael-order2-nonrigid,
  div57     data/cn2_divisible_5_7.tsv of this repository,
  forced    data/searches/cn2_forced_p_runs.jsonl.gz of this repository.
Usage: make_witnesses.py PATH/TO/cn2_witnesses_512.tsv
"""
import math, sys, textwrap

SRC = {'C30': 'census', 'NR': 'nonrigid', 'NRM': 'div57', 'new': 'forced'}
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
out = []
for p, digits, src, n, primes in rows:
    n, ps = int(n), list(map(int, primes.split()))
    tp = [q for q in ps if (n - 1) % (q * q - 1) and (n - q) % (q * q - 1) == 0]
    out.append((int(p), f'{math.log10(n):.3f}', len(ps), ','.join(map(str, tp)) or '-',
                SRC[src], n, ps))

with open('data/cn2_prime_witnesses_512.tsv', 'w') as f:
    f.write('p\tlog10\tk\ttype_p\tsource\tn\tprimes\n')
    for p, lg, k, tp, src, n, ps in out:
        f.write(f'{p}\t{lg}\t{k}\t{tp}\t{src}\t{n}\t{" ".join(map(str, ps))}\n')

forced = sorted(p for p, *_, src, n, ps in [(r[0], r[4], r[5], r[6]) for r in out] if src == 'forced')
digits = {p: len(str(n)) for p, lg, k, tp, src, n, ps in out}
head = f"""# Terms of A175531 (Carmichael numbers of order 2), one for each prime 5 <= p < 512.
# Line by line: p, then a term k divisible by p, log10(k), the type-p (non-rigid) primes of k
# separated by commas ('-' if none, i.e. k is rigid), and all prime factors of k, increasing.
# So every prime p with 5 <= p < 512 divides some term of A175531. (No term is divisible by 2 or 3.)
# For each p, k is the SMALLEST term divisible by p that we know, not necessarily the smallest that
# exists. For {sum(1 for r in out if r[4] == 'census')} primes it is a term below 10^30 (the b-file). The smallest known terms divisible by
# 5 and by 7 have {digits[5]} and {digits[7]} digits; for every other p < 512 the smallest known has at most
# {max(d for p, d in digits.items() if p > 7)} digits. Every k here has between {min(r[2] for r in out)} and {max(r[2] for r in out)} prime factors.
{textwrap.fill('The terms for p = ' + ', '.join(map(str, forced)) + ' come from searches made for this file:', width=100, initial_indent='# ', subsequent_indent='# ')}
# for each, a modulus D with p^2-1 | D and p not dividing D, and a complete meet-in-the-middle
# search for subsets S of 63 primes q with q^2-1 | D and p*prod(S) == 1 (mod D).
# Every k was verified directly: its listed factors are distinct primes whose product is k, and
# k == 1 or k == q (mod q^2-1) for every prime q | k. The statement "every prime 5 <= p < 512 divides
# a term" is also proved in Lean 4 (pudepiedj/Carmichael_Lean, CN2Lean/PrimeCoverage512.lean).
# Source and verifier: https://github.com/pudepiedj/carmichael-order2-nonrigid-multi
#
"""
with open('data/a175531_primes512.txt', 'w') as f:
    f.write(head)
    for p, lg, k, tp, src, n, ps in out:
        f.write(f'{p} {n} {lg} {tp} {" ".join(map(str, ps))}\n')
print(len(out), 'witnesses; forced:', forced)
