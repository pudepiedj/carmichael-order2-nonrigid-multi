# Carmichael numbers of order 2 with two or more exceptional primes, examples divisible by 5 or 7, and one for every prime below 512 as its smallest prime factor

This repository publishes **1,407 Carmichael numbers of order 2** (OEIS [A175531](https://oeis.org/A175531)), every one verified from scratch:

- **851 with two or more primes $p$ at which**

  $$n \equiv p \pmod{p^2-1}$$

  instead of $n \equiv 1$: **839 with two** such primes, **11 with three** and **1 with four**. The one with four has 2,712 digits and 520 prime factors. As far as we know it is the first.
- **556 divisible by 5 or 7**: 8 by 5 and 548 by 7. None of these contains a non-rigid prime as a factor.

Version 1.2 adds a table of **95 Carmichael numbers of order 2, one divisible by each prime $5 \le p < 512$**: for each $p$, the smallest we know. So every prime from 5 to 509 divides a term of A175531. (No term is divisible by 2 or 3.) See [Every prime below 512](#every-prime-below-512).

Version 1.3 strengthens this: a table of **95 Carmichael numbers of order 2 whose *smallest* prime factor is each prime $5 \le p < 512$**. So every prime from 5 to 509 is the smallest prime factor of a term of A175531. For 18 of the primes the number is the smallest term with that smallest prime factor; for the other 77 the smallest such term exceeds $10^{30}$. See [Every prime below 512 as the smallest prime factor](#every-prime-below-512-as-the-smallest-prime-factor).

| | numbers | smallest found | file |
|---|---|---|---|
| two type-$p$ primes | 839 | $\approx 4.07\cdot 10^{66}$ | `cn2_nonrigid_multi.tsv` (834), `cn2_ktree_multi.tsv` (5) |
| three type-$p$ primes | 11 | $\approx 1.96\cdot 10^{123}$ | `cn2_nonrigid_multi.tsv` (10), `cn2_ktree_multi.tsv` (1) |
| **four type-$p$ primes** | **1** | $\approx 1.87\cdot 10^{2711}$ | `cn2_ktree_multi.tsv` |
| divisible by 5 | 8 | 106 digits | `cn2_divisible_5_7.tsv` |
| divisible by 7 | 548 | 65 digits | `cn2_divisible_5_7.tsv` |

**These are examples, not a complete list.** A construction finds the numbers on the moduli it is given; it does not sweep everything below a bound. Nothing here says how many such numbers lie below any bound, or that the smallest one found is the smallest that exists.

Version 1.0 held the 844 found with Howe's construction. **Version 1.1 (20 November 2026)** adds two further sets of examples, each in its own file and checked by the same verifier:
- **7 more found by a different method**, the Wagner k-tree: 5 with two type-$p$ primes, 1 with three, and **1 with four**. The last has 2,712 digits and 520 prime factors. As far as we know it is the first with four.
- **556 Carmichael numbers of order 2 divisible by 5 or 7**: 8 divisible by 5 and 548 divisible by 7. All are rigid (no type-$p$ prime). The smallest found have 106 digits (by 5) and 65 digits (by 7), and both were also verified in Lean. No term of A175531 below $10^{30}$ is divisible by 5 or 7.

**Version 1.2 (17 December 2026)** adds the table of one Carmichael number of order 2 for each prime $5 \le p < 512$, its own a-file `data/a175531_primes512.txt`, the 17 searches that supplied 16 of the 95, and their check in `verify_multi.py`. Nothing in version 1.1 changed.

**Version 1.3 (18 December 2026)** adds the table of one Carmichael number of order 2 with smallest prime factor $p$ for each prime $5 \le p < 512$, its a-file `data/a175531_least512.txt`, the 62 searches that supplied 62 of the 95, and their check in `verify_multi.py`. Nothing in version 1.2 changed, except that `tools/primes512/ladderp.py` gained the option `--least`.

All 1,407 numbers of version 1.1 are in one OEIS a-file, `data/a175531_composite.txt` (see [Files](#files)). It was published in [A175531](https://oeis.org/A175531) as [`a175531_1.txt`](https://oeis.org/A175531/a175531_1.txt) in revision 57 (26 November 2026), together with a link to this repository and two comments on these numbers. The published file is byte-for-byte identical to the one here.

As far as we know, these are the first substantial lists of such numbers. The first examples, 32 with two such primes and 2 with three, were published with the non-rigid dataset [carmichael-order2-nonrigid](https://github.com/pudepiedj/carmichael-order2-nonrigid) and in the A175531 a-file of non-rigid examples. All 34 are included here.

## The definition

A **Carmichael number of order 2** (Howe 2000) is a squarefree composite $n$ with

$$n \equiv 1 \ \text{ or } \ n \equiv p \pmod{p^2-1} \quad\text{for every prime } p \mid n .$$

| at a prime $p \mid n$ | condition | the map $x \mapsto x^n$ on $\mathbb F_{p^2}$ |
|---|---|---|
| rigid | $n \equiv 1 \pmod{p^2-1}$ | the identity |
| **type $p$** | $n \equiv p \pmod{p^2-1}$ | conjugation, $a+b\sqrt d \mapsto a-b\sqrt d$ |

Below, a **type-$p$ prime** of $n$ means a prime $p \mid n$ with $n \equiv p \pmod{p^2-1}$. A number with at least one is **non-rigid**. Most known non-rigid numbers have exactly one; this repository collects those with two, three or four. Every number here also has rigid primes: between 21 and 516 of them.

## The smallest examples

| $\log_{10} n$ | primes | type-$p$ primes | prime factors |
|---|---|---|---|
| 66.61 | 24 | 193, 54721 | 31 · 37 · 47 · 79 · 131 · 139 · 181 · **193** · 229 · 233 · 251 · 307 · 463 · 521 · 571 · 599 · 811 · 967 · 2029 · 3191 · 15731 · 19603 · 51679 · **54721** |
| 72.07 | 23 | 1153, 21121 | 53 · 97 · 151 · 311 · 373 · 521 · 811 · 881 · 929 · 991 · **1153** · 1217 · 1301 · 1871 · 2729 · 3191 · 4159 · 4409 · 4523 · 5279 · 5851 · **21121** · 23561 |
| 73.87 | 27 | 2017, 16417 | 43 · 47 · 53 · 61 · 109 · 131 · 139 · 181 · 199 · 239 · 373 · 379 · 433 · 461 · 521 · 571 · 701 · 811 · 919 · 1427 · 1871 · **2017** · 2393 · 2851 · 4003 · **16417** · 62929 |
| 123.29 | 40 | 673, 2017, 2593 | 53 · 61 · 103 · 139 · 181 · 197 · 199 · 239 · 307 · 311 · 379 · 419 · 461 · 463 · 571 · **673** · 701 · 881 · 919 · 967 · 1427 · 1429 · 1451 · 1871 · **2017** · 2393 · 2549 · **2593** · 2729 · 3191 · 4003 · 4049 · 4409 · 4523 · 5851 · 7019 · 11593 · 13339 · 47431 · 244529 |

The first is $n = 4069102870769402987082853488399399844592940278481006187263781896001$. At 22 of its primes $n \equiv 1 \pmod{q^2-1}$; at 193 and 54721, $n \equiv p \pmod{p^2-1}$. Anyone can check this from the factorisation.

## What the dataset holds

| type-$p$ primes per number | numbers | range of $\log_{10} n$ | type-$p$ sets |
|---|---|---|---|
| two | 834 | 66.6 to 148.2 | 86 pairs |
| three | 10 | 123.3 to 160.5 | 4 triples |
| **all** | **844** | | |

The k-tree finds, in `data/cn2_ktree_multi.tsv`:

| type-$p$ primes | numbers | $\log_{10} n$ | type-$p$ set | $L_0$ |
|---|---|---|---|---|
| two | 5 | 1067.3 to 1214.3 | {15361, 64513} | $1950958217452924136658625493624755200$ |
| three | 1 | 2325.4 | {15361, 64513, 101377} | $12792433031838823564070607361697519846400$ |
| four | 1 | 2711.3 | {1153, 9601, 20353, 26497} | $6902317147741535239288847084595918052123200 = 2^6\cdot 3^6\cdot 5^2\cdot 7^2\cdot 11^2\cdot 13\cdots 97$ |

The numbers divisible by 5 or 7, in `data/cn2_divisible_5_7.tsv`:

| divisor | numbers | digits | how found |
|---|---|---|---|
| 5 | 8 | 106 to 252 | 4 from a Wagner 4-list search; 4 from forced-5 meet-in-the-middle searches of the pools of 5-free divisors of $L_5$ (seven pools searched completely, an eighth in part, 17 not run) |
| 7 | 548 | 65 to 139 | complete meet-in-the-middle searches of the pool of $L_7$ (323), of $L_7/47$ (14) and $L_7/29$ (1), and of 48 further divisors of $L_7$ (210) |

Every one divisible by 5 is $\equiv 3025 \pmod{5040}$. Each search of a fixed pool is complete for that pool; the lists are complete for nothing else.

The numbers with two type-$p$ primes, by size:

| $\log_{10} n$ | 60s | 70s | 80s | 90s | 100s | 110s | 120s | 130s | 140s |
|---|---|---|---|---|---|---|---|---|---|
| numbers | 1 | 11 | 55 | 151 | 243 | 224 | 113 | 33 | 3 |

The commonest pairs are {193, 6337} (140 numbers), {673, 2017} (76), {673, 2593} (50), {1153, 9601} (47) and {193, 27457} (35). The ten with three type-$p$ primes use {673, 2017, 2593} (6), {673, 2017, 3361} (2), {673, 2017, 7393} (1) and {673, 2593, 8353} (1). These counts reflect where we searched, not how such numbers are distributed.

Every type-$p$ prime here is $\equiv 1 \pmod{24}$. That is necessary whenever $n$ also has a rigid prime, and every number here does.

## Found against predicted

Each search fixes a modulus $L_0$ and a set $T$ of type-$p$ primes. A simple count model predicts its yield as $2^{\lvert P'\rvert}/\varphi(L)$, where $L = \mathrm{lcm}(L_0,\ p^2-1 : p \in T)$ and $P'$ is the pool of primes $q \nmid L_0$ with $q^2 - 1 \mid L_0$, less any prime dividing some $p^2-1$.

| type-$p$ primes | searches | hits found | hits predicted | distinct numbers |
|---|---|---|---|---|
| two | 2,484 | 937 | 900.1 | 834 |
| three | 56 | 10 | 15.1 | 10 |

A hit is one number found by one search. A number found by several searches counts once in the dataset, and its `times_found` says how many searches found it.

The model fits the pairs well. Ten hits against 15.1 predicted for the triples is low, but not alarmingly so: a Poisson count with mean 15.1 is 10 or less about 11% of the time. The triple searches are also not independent, since they share sets $T$ and moduli $L_0$.

## Files

| file | contents |
|---|---|
| `data/cn2_nonrigid_multi.tsv` | the dataset (below) |
| `data/a175531_multi.txt` | the same 844 numbers as an OEIS a-file: the 10 with three type-$p$ primes, then the 834 with two |
| `data/cn2_ktree_multi.tsv` | the 7 k-tree finds, in the same format as the dataset |
| `data/cn2_divisible_5_7.tsv` | the 556 divisible by 5 or 7: `log10`, `k`, `divisor`, `generator` (the modulus searched), `method`, `n`, `primes` |
| `data/a175531_composite.txt` | the OEIS a-file of all 1,407: Part 1 divisible by 5, Part 2 by 7, Part 3 four type-$p$ primes, Part 4 three, Part 5 two. Published as A175531's `a175531_1.txt` (revision 57) |
| `data/cn2_prime_witnesses_512.tsv` | version 1.2: one number for each prime $5 \le p < 512$: `p`, `log10`, `k`, `type_p` (`-` if rigid), `source`, `n`, `primes` |
| `data/a175531_primes512.txt` | the same 95 as an OEIS a-file, one line per prime: `p`, the number, `log10`, `type_p`, its prime factors |
| `data/searches/cn2_forced_p_runs.jsonl.gz` | version 1.2: the 17 forced-$p$ searches, with every solution (268,237) |
| `data/cn2_least_witnesses_512.tsv` | version 1.3: for each prime $5 \le p < 512$, a number with smallest prime factor $p$, in the columns of `cn2_prime_witnesses_512.tsv` |
| `data/a175531_least512.txt` | the same 95 as an OEIS a-file, in the format of `a175531_primes512.txt` |
| `data/searches/cn2_least_runs.jsonl.gz` | version 1.3: the 62 smallest-prime searches, with every solution (172,533) |
| `data/searches/cn2_ktree_runs.jsonl` | the k-tree run records for sets of two or more type-$p$ primes (7 runs, including 4 null runs) |
| `data/searches/*.jsonl` | the search records: one line per search, with $L_0$, $T$, pool size, prediction, run time and every value found |
| `data/targets/` | the priced sets that were searched: `cn2_twin_pairs.json.gz` (pairs) and `cn2_triple_sets.json` (triples) |
| `data/SHA256SUMS` | SHA-256 hashes of the files above |
| `verify_multi.py` | checks every number and every search record from scratch, standard library only |
| `tools/` | the search programs, as used (below) |

The dataset is tab-separated, with one header line and then one row per number, sorted by $n$:

| column | meaning |
|---|---|
| `log10` | $\log_{10} n$, to 3 decimals |
| `k` | the number of prime factors |
| `type_p` | the type-$p$ primes, comma-separated |
| `L_R` | the rigid part, $\mathrm{lcm}(q^2-1)$ over the rigid primes $q$ |
| `times_found` | how many searches $(L_0, T)$ produced $n$ |
| `n` | the number |
| `primes` | its prime factors, space-separated |

## Checking it

```bash
cd data && shasum -a 256 -c SHA256SUMS && cd ..
python3 verify_multi.py --afile data/a175531_composite.txt --searches data/searches/cn2_t*.jsonl \
    --ktree data/cn2_ktree_multi.tsv --ktree-searches data/searches/cn2_ktree_runs.jsonl \
    --div57 data/cn2_divisible_5_7.tsv --witnesses data/cn2_prime_witnesses_512.tsv \
    --witness-afile data/a175531_primes512.txt --forced data/searches/cn2_forced_p_runs.jsonl.gz \
    --least data/cn2_least_witnesses_512.tsv --least-afile data/a175531_least512.txt \
    --least-searches data/searches/cn2_least_runs.jsonl.gz
```

The original check of version 1.0, `python3 verify_multi.py --afile data/a175531_multi.txt --searches data/searches/cn2_t*.jsonl`, still works.

For every row, `verify_multi.py` checks that:
- the listed factors are distinct primes, and their product is $n$;
- $n \equiv 1$ or $p \pmod{p^2-1}$ at every prime, so $n$ is of order 2;
- the type-$p$ primes are exactly those listed, and there are at least two;
- `L_R` and `log10` are correct;
- the rows are strictly increasing, so no number appears twice.

With `--afile` it checks that every a-file number is in the dataset with the same type-$p$ primes. With `--searches` it reads the search records and checks that:
- every value a search reports is in the dataset, with type-$p$ set $T$ and $n \equiv 1 \pmod{L_0}$;
- `times_found` matches the number of searches reporting each number;
- every number came from some search.

A search that appears twice in the records, because it was rerun, is counted once. The check then prints the found-against-predicted table above. It needs only Python 3, and the full check above takes about 3 seconds. With `--ktree` it checks the k-tree rows in the same way, and with `--ktree-searches` that every k-tree row was reported by a run with the same type-$p$ set and $n \equiv 1 \pmod{L_0}$. With `--div57` it checks that every number divisible by 5 or 7 is a product of the listed distinct primes, that 5 or 7 is among them, and that $n \equiv 1 \pmod{p^2-1}$ at every prime. With `--afile` every a-file number must be in one of the datasets with the same factors and the same type-$p$ primes. The last run gave:

```
"rows": 844, "verified": 844, "failed": 0, "order_violations": 0
2 primes p: 2484 searches, 937 hits against 900.1 predicted, 834 distinct numbers
3 primes p: 56 searches, 10 hits against 15.1 predicted, 10 distinct numbers
k-tree: 7 rows, 7 verified; by number of primes p: 2: 5, 3: 1, 4: 1
k-tree runs: 7 records, 7 reports, every k-tree row accounted for: True
divisible by 5 or 7: 556 rows, 556 verified (5: 8, 7: 548), smallest with 5: 106 digits, with 7: 65 digits
a-file: 1407 numbers, 1407 found in the datasets with the same primes p and factors
forced-p searches: 17 runs, 268237 solutions, 268237 distinct rigid CN2s, for p = 157, 179, 277, ..., 503
witnesses: 95 rows, 95 verified, covering every prime 5 <= p < 512: True; prime factors per witness 8 to 33
witness a-file: 95 lines, 95 match the table
smallest-prime searches: 62 runs, 172533 solutions, each a rigid CN2 with smallest prime p, for 62 primes p from 73 to 509
smallest-prime witnesses: 95 rows, 95 verified, each with smallest prime factor p, covering every prime 5 <= p < 512: True; sources census 18, div57 2, forced 6, least 62, nonrigid 7
smallest-prime a-file: 95 lines, 95 match the table
ALL ROWS VERIFIED
```

## How they were found

Howe's construction fixes a modulus $L_0$ and a type-$p$ set $T$, and looks for

$$n = \Big(\prod_{p \in T} p\Big)\, n_0, \qquad n_0 \text{ squarefree over the pool } P(2,L_0) = \lbrace q \nmid L_0 : q^2-1 \mid L_0\rbrace,$$

with $n \equiv 1 \pmod{L_0}$, $n \equiv 1 \pmod{q^2-1}$ at every $q \mid n_0$, and $n \equiv p \pmod{p^2-1}$ at every $p \in T$. A meet-in-the-middle engine solves each such problem exhaustively, so for a fixed $(L_0, T)$ the search is complete. The dataset is incomplete only because just some pairs $(L_0, T)$ were searched.

The candidates were priced by the count model over the generators of the "box" used for the non-rigid dataset. The cheapest sets per unit of expected yield were then run:

| search | searches | pool sizes $\lvert P'\rvert$ | run time | hits |
|---|---|---|---|---|
| two type-$p$ primes, first searches (September 2026) | 101 | 58–69 | 0.7 h | 33 |
| two type-$p$ primes, harvest (November 2026) | 2,383 | 65–72 | 11.9 h | 904 |
| three type-$p$ primes, first search (September 2026) | 1 | 83 | 8.2 h | 2 |
| three type-$p$ primes, harvest (November 2026) | 56 | 73–84 | 8.9 h | 10 |

The three-prime harvest includes a rerun of the first search, so the two rows share 2 hits.

In the two harvests, every set $T$ was checked against the necessary conditions on sets of type-$p$ primes before it was run:
- every member is $\equiv 1 \pmod{24}$;
- every member has the same 2-adic valuation of $p-1$;
- no odd prime divides both $p+1$ for one member and $p'-1$ for another;
- no member divides another's $p^2-1$.

The programs in `tools/` are the ones used, copied as they were run:

| program | role |
|---|---|
| `cn2x/fast/cn2ss4.c` | the four-list meet-in-the-middle engine in C (compiled on first use with `clang`) |
| `cn2_nonrigid_search_fast.py` | Howe's construction for a set $T$ on one $L_0$, driving `cn2ss4` |
| `cn2_nonrigid_search.py`, `cn2_systematic_fast_SS.py`, `cn2_nonrigid_scout.py` | the original construction, pools and admissibility (the first searches) |
| `cn2_twin_scout.py`, `cn2_multi_scout.py` | price pairs and larger sets on the box generators |
| `cn2_triple_harvest.py` | runs the priced sets, best expected yield per hour first, resumably; checks the conditions above |
| `cn2_nonrigid_collect.py` | merges every search's results, including the one-type-$p$ searches of the earlier dataset, re-verifies them and writes `cn2_nonrigid_all.tsv.gz`; `data/cn2_nonrigid_multi.tsv` is exactly its rows with two or more type-$p$ primes |
| `cn2_multi_afile.py` | writes the a-file from the dataset |
| `cn2_ktree.py`, `cn2_rich_multi_scout.py`, `cn2x/fast/cn2kt.c`, `pool2.c`, `ktjoin.c` | the Wagner k-tree (version 1.1): $2^m$ lists over a pool of huge generators, depth-first in C; every hit is verified exactly. It shows existence only and cannot certify a count or a minimum |
| `div57/` | the searches for numbers divisible by 5 or 7 (version 1.1): `cn2_systematic_fast_chunked.py` (complete MITM of the $L_7$ pool), `mitm7.c` and `mitm7x.c` (forced-7 and forced-5 MITM), `ktree.c` (Wagner 4-list) |
| `cn2_composite_afile.py` | writes `data/a175531_composite.txt` from the three datasets and re-verifies it |
| `primes512/` | version 1.2: `ladderp.py` (choose the modulus $D$ and pool for a forced prime), `make_runs.py` (pack the search output), `make_witnesses.py` (write the witness table and a-file) |

They need `sympy`, `numpy` and `numba` (see `requirements.txt`), and they read and write their records in their own folder. The scouts read the box table `cn2_box_fecundity.csv`, which is not included. Their outputs, the priced sets actually searched, are in `data/targets/`. To rerun a harvest, copy the sets into `tools/`, for example:

```bash
cp data/targets/cn2_triple_sets.json tools/
cd tools
python3 cn2_triple_harvest.py --pmax 84 --hours 8      # resumable: repeat the same command
```

## Every prime below 512

`data/cn2_prime_witnesses_512.tsv` gives, for each prime $5 \le p < 512$, a Carmichael number of order 2 divisible by $p$: the smallest we know, not necessarily the smallest that exists. The column `source` says where each came from:

| source | primes $p$ | where the number is |
|---|---|---|
| `census` | 72 | a term below $10^{30}$, in the certified census (the b-file of A175531) |
| `nonrigid` | 5 (193, 269, 373, 443, 491) | the non-rigid dataset [carmichael-order2-nonrigid](https://github.com/pudepiedj/carmichael-order2-nonrigid); each has the single type-$p$ prime 193 |
| `div57` | 2 (5, 7) | `data/cn2_divisible_5_7.tsv` |
| `forced` | 16 | `data/searches/cn2_forced_p_runs.jsonl.gz` |

The 16 primes from the forced searches are 157, 179, 277, 283, 293, 317, 347, 353, 367, 383, 421, 439, 457, 467, 487 and 503. For 277, 317, 347, 383, 421, 457, 467 and 503 no example was known before. Each of these has a large prime factor in $p^2-1$: $(p-1)/4 = 79$ for 317, and $(p-1)/2$ or $(p+1)/2$ is prime for the other seven. A modulus built from small primes therefore never contains $p^2-1$, which is why the earlier searches missed them.

A forced search fixes $p$ and a modulus $D$ with $p^2-1 \mid D$ and $p \nmid D$. It takes 63 primes $q \nmid D$ with $q^2-1 \mid D$, chosen by `tools/primes512/ladderp.py` to make $\varphi(D)$ as small as it can, and finds every subset $S$ of them with $p\prod S \equiv 1 \pmod D$, using `tools/div57/mitm7.c` (`./mitm7 p 31 32 32 < pool > sol`). Each such $p\prod S$ is a rigid Carmichael number of order 2 divisible by $p$. Each search took 2 to 3 minutes and about 68 GB of memory, and found between 3,961 and 50,598 numbers. The search for 317 also supplied the witness for 157.

The witnesses are short: each has between 8 and 33 prime factors, with median 11. More than 20 occur only for 5 (33), 491 (24), 7 (22) and 443 (21).

With `--witnesses`, `--witness-afile` and `--forced`, `verify_multi.py` checks that:
- every witness is a Carmichael number of order 2 divisible by its $p$, with the type-$p$ primes listed;
- the column `p` runs through the primes from 5 to 509, each once;
- every line of the a-file matches the table;
- every solution of every forced search satisfies $p\prod S \equiv 1 \pmod D$, with $p^2-1 \mid D$ and $q^2-1 \mid D$ for every pool prime $q$;
- every witness from `forced` is among those solutions.

The same statement, that every prime $5 \le p < 512$ divides a Carmichael number of order 2, is proved in Lean 4 from these factorisations, with the standard axioms only: `PrimeCoverage.prime_dvd_carmichael2_lt_512` in [`CN2Lean/PrimeCoverage512.lean`](https://github.com/pudepiedj/Carmichael_Lean/blob/main/CN2Lean/PrimeCoverage512.lean).

We have not searched above 512.

## Every prime below 512 as the smallest prime factor

`data/cn2_least_witnesses_512.tsv` (version 1.3) gives, for each prime $5 \le p < 512$, a Carmichael number of order 2 whose **smallest** prime factor is $p$: the smallest we know. That is stronger than the table above, whose number for $p$ usually has smaller prime factors as well. The column `source` says where each came from:

| source | primes $p$ | where the number is |
|---|---|---|
| `census` | 18 (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 67, 71, 89, 101, 113) | a term below $10^{30}$, in the certified census (the b-file of A175531) |
| `nonrigid` | 7 (61, 103, 131, 137, 139, 151, 181) | the non-rigid dataset [carmichael-order2-nonrigid](https://github.com/pudepiedj/carmichael-order2-nonrigid); each has one type-$p$ prime: 673 for 61, 2017 for 103, 193 for the other five |
| `div57` | 2 (5, 7) | `data/cn2_divisible_5_7.tsv`; both have smallest prime 5 or 7 |
| `forced` | 6 (79, 97, 107, 109, 127, 191) | `data/searches/cn2_forced_p_runs.jsonl.gz`, from the version 1.2 searches for larger primes |
| `least` | 62 | `data/searches/cn2_least_runs.jsonl.gz` |

The census is complete below $10^{30}$, and the smallest prime factors of its terms are exactly the 18 primes in the first row. So for those 18 the number here is the smallest term with that smallest prime factor, and for each of the other 77 primes the smallest such term exceeds $10^{30}$. For those 77 the number here is only the smallest we know.

A smallest-prime search is a forced search whose pool primes all exceed $p$. It fixes $p$ and a modulus $D$ with $p^2-1 \mid D$ and $p \nmid D$, takes primes $q > p$ with $q \nmid D$ and $q^2-1 \mid D$, and finds every subset $S$ with $p\prod S \equiv 1 \pmod D$. Each such $p\prod S$ is a rigid Carmichael number of order 2 with smallest prime factor $p$.
- For 61 primes, `tools/primes512/ladderp.py p --least` chose $D < 2^{63}$ with 63 pool primes, and `tools/div57/mitm7.c` searched it (`./mitm7 p 30 33 threads < pool > sol`). Most took between 1 and 5 minutes.
- For 503, $503^2-1 = 2^4\cdot 3^2\cdot 7\cdot 251$, and no $D < 2^{63}$ has 64 pool primes above 503. `tools/least512/ladder503.py` took $D = 2^8\cdot 3^4\cdot 5^2\cdot 7\cdot 11\cdot 13\cdot 17\cdot 19\cdot 23\cdot 29\cdot 31\cdot 41\cdot 251 \approx 2^{65.0}$ with 68 pool primes, written as two coprime factors below $2^{63}$ (`D_parts`). `tools/div57/mitm7x.c` searched all 68 in 23 minutes (`./mitm7x 503 32 36 threads < pool > sol`).

The 62 searches found 172,533 numbers, between 7 (for 479) and 45,442 (for 73), against 173,167 expected (the sum of $2^{|\text{pool}|}/\varphi(D)$ over the searches): a ratio of 0.996. The table gives the smallest solution for each $p$. Those have between 47 and 98 digits. Over the whole table, every number has 15 to 98 digits except those for 5 (106) and 7 (65), and between 8 and 33 prime factors. `tools/least512/make_least_runs.py` packs the searches, `make_least_witnesses.py` writes the table, and `build_least_afile.py` (with `least_afile_header.txt`) writes the a-file, re-verifying every term.

With `--least`, `--least-afile` and `--least-searches`, `verify_multi.py` checks that:
- every row is a Carmichael number of order 2 with the type-$p$ primes listed, and its smallest prime factor is $p$;
- the column `p` runs through the primes from 5 to 509, each once;
- every line of the a-file matches the table;
- in every smallest-prime search, $p^2-1 \mid D$, and every pool prime $q$ exceeds $p$, with $q^2-1 \mid D$; every solution satisfies $p\prod S \equiv 1 \pmod D$; and `D_parts`, where given, are coprime with product $D$;
- every number from `least` is the smallest solution of the search for its $p$, and every number from `forced` is among the version 1.2 solutions (so give `--forced` too).

The same statement, that every prime $5 \le p < 512$ is the smallest prime factor of a Carmichael number of order 2, is proved in Lean 4 from these factorisations, with the standard axioms only: `PrimeCoverage.prime_minFac_carmichael2_lt_512` in [`CN2Lean/PrimeCoverage512.lean`](https://github.com/pudepiedj/Carmichael_Lean/blob/main/CN2Lean/PrimeCoverage512.lean).

We have not searched above 512.

## Licence

MIT. See `LICENSE`.
