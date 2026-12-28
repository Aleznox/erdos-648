# Erdős #648 — exact g(N) up to 10^9

Let `P(m)` be the greatest prime factor of `m` and `g(n)` the largest
`t` such that there exist `2 <= a_1 < ... < a_t < n` with
`P(a_1) > P(a_2) > ... > P(a_t)`. Cambie (2025) proved
`g(n) ≍ sqrt(n / ln n)` with any limiting constant in `[2, 2*sqrt(2)]`;
whether the constant exists is open. This repository is a finite
exact computation only; it says nothing about the limit.

## Claim

Exact values (new ones in bold):

| n | g(n) | g(n)/sqrt(n/ln n) |
|---|---|---|
| 1,000 | 26 | 2.160935577 |
| 2,048 | 35 | 2.135561788 |
| 10,000 | 75 | 2.276140694 |
| 65,536 | 184 | 2.393594507 |
| 10^6 | 645 | 2.397414812 |
| 10^7 | 1,891 | 2.400758047 |
| 2^25 | 3,348 | 2.405986789 |
| 5·10^7 | 4,029 | 2.399034113 |
| **10^8** | **5,597** | 2.402194370 |
| **2·10^8** | **7,757** | 2.398019054 |
| **5·10^8** | **11,991** | 2.400005085 |
| **10^9** | **16,635** | 2.394704356 |

The maximum of `g(n)/sqrt(n/ln n)` over `n <= 10^9` is
`2.429252507356`, attained at `n = 25,601` (`g = 122`); it does not
move between `5·10^7` and `10^9`. (The ratio is evaluated at the
points where `g` jumps: between jumps `g` is constant and
`sqrt(n/ln n)` increases, so the maximum over all `n` is attained at
a jump point.)

## Prior work and credit

Submission `qw15ku` (VERIFIED 2026-12-25 on erdosproblemaday.com;
repository `davidbp87-droid/erdos-648-exact-g-5e7`) computed `g` up
to `5·10^7`, including `g(5·10^7) = 4029` and the maximum ratio
above. All values up to `5·10^7` here reproduce theirs and are not
claimed as new. The new content is the extension to `10^9`
(twenty times the previous range) and the confirmation that the
ratio maximum is unchanged over the extended range. No values
beyond `5·10^7` were located on 2026-12-25 in web or GitHub
searches; no claim of absolute bibliographic novelty is made.
OEIS A391750 lists this sequence.

## Method

`g648.c` processes `m = 2, 3, ...` in blocks of `2^20`. A segmented
sieve divides out every prime `p <= sqrt(N)`; afterwards the residual
is `1` or a prime `> sqrt(N)` (a product of two such primes would
exceed `N`), so `P(m)` is the residual if `> 1`, else the largest
small prime factor recorded. Patience sorting maintains
`tails[k]` = the largest possible last value `P(a_{k+1})` of a valid
sequence of length `k+1` seen so far; `tails` is strictly
decreasing, and for `x = P(m)` the best sequence ending at `m` has
length `1 + #{k : tails[k] > x}`, found by binary search. The final
length of `tails` after processing all `m < N` is `g(N)` exactly.

## Verification

```
python3 verify_erdos648.py --quick   # to 5*10^7, ~9 s
python3 verify_erdos648.py           # full, to 10^9, ~2.5 min
```

The verifier (stdlib only, plus a C compiler) checks: brute-force
`O(n^2)` DP from the definition against the patience logic for
`n <= 1000`; an independent pure-Python implementation (linear sieve
+ `bisect`) reproducing the published checkpoints up to `2·10^6`;
a sensitivity control that must reject a perturbed value; and a full
rerun of `g648.c` checking every table entry and the ratio maximum.
It ends with `PASS`.

## Provenance

Computation, code and text produced with AI assistance (Mega, a Muse
agent) under the direction of Aleznox, who selected the target and
scope. No independent human verification is claimed beyond the
reproducible checks above. MIT licence.
