#!/usr/bin/env python3
"""Verifier for Erdos #648 exact g(N) values up to 10^9.

g(n) = max t such that 2 <= a_1 < ... < a_t < n and the greatest
prime factors P(a_i) strictly decrease.

Checks, in order:
 1. Brute-force O(n^2) DP from the definition for n <= 1000.
 2. An independent pure-Python implementation (linear sieve for P(m)
    + patience sorting via bisect) up to n = 2,000,000, reproducing
    the published checkpoints g(1000)=26, g(2048)=35, g(10^4)=75,
    g(65536)=184, g(10^6)=645.
 3. Sensitivity control: the checkpoint checker must reject a
    perturbed expected value.
 4. Compile g648.c and rerun it.  --quick stops at N = 5*10^7
    (the previously published frontier, ~7 s); full mode runs to
    N = 10^9 (~2.5 min) and checks every claimed value, including
    the maximum of g(n)/sqrt(n/ln n) over n <= 10^9.

Prior frontier credited: submission qw15ku (VERIFIED 2026-12-25,
davidbp87-droid/erdos-648-exact-g-5e7) computed g up to 5*10^7 with
g(5*10^7) = 4029 and max ratio 2.429252507356 at n = 25601.
"""
import bisect
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

PUBLISHED = {1000: 26, 2048: 35, 10000: 75, 65536: 184,
             1000000: 645, 10000000: 1891, 33554432: 3348,
             50000000: 4029}
NEW = {100000000: 5597, 200000000: 7757, 500000000: 11991,
       1000000000: 16635}
MAXRATIO = 2.429252507356
MAXRATIO_N = 25601


def check_table(got, expected, label):
    for n, g in expected.items():
        if got.get(n) != g:
            raise AssertionError(
                f"{label}: g({n}) = {got.get(n)}, expected {g}")


def gpf_sieve(N):
    """Greatest prime factor of every m <= N, linear sieve."""
    gpf = [0] * (N + 1)
    primes = []
    for i in range(2, N + 1):
        if gpf[i] == 0:
            gpf[i] = i
            primes.append(i)
        for p in primes:
            if p > gpf[i] or i * p > N:
                break
            gpf[i * p] = max(gpf[i], p)
    return gpf


def brute_g(gpf, n):
    best = [0] * n
    for m in range(2, n):
        best[m] = 1 + max((best[a] for a in range(2, m)
                           if gpf[a] > gpf[m]), default=0)
    return max(best[2:], default=0)


def patience_g(gpf, N, checkpoints):
    """g(n) for checkpoint n <= N.  tails[k] = largest possible last
    P-value of a valid sequence of length k+1; tails is decreasing,
    so -tails is increasing and bisect applies."""
    neg = []
    out = {}
    for m in range(2, N):
        x = gpf[m]
        k = bisect.bisect_left(neg, -x)  # first tails[k] <= x
        if k == len(neg):
            neg.append(-x)
        elif x > -neg[k]:
            neg[k] = -x
        if m + 1 in checkpoints:
            out[m + 1] = len(neg)
    return out


def main():
    quick = "--quick" in sys.argv
    N = 50_000_000 if quick else 1_000_000_000

    gpf = gpf_sieve(2_000_000)
    for n in (10, 50, 100, 500, 1000):
        b = brute_g(gpf, n)
        p = patience_g(gpf, n, {n})[n]
        assert b == p, (n, b, p)
    print("brute-force DP == patience for n in {10,50,100,500,1000}: OK")

    got = patience_g(gpf, 2_000_000,
                     {1000, 2048, 10000, 65536, 1000000, 2000000})
    check_table(got, {k: v for k, v in PUBLISHED.items() if k <= 10**6},
                "python")
    assert got[2000000] == 888, got[2000000]
    print("independent Python implementation to 2*10^6, "
          "published checkpoints reproduced: OK")

    try:
        check_table(got, {1000: 27}, "sensitivity")
    except AssertionError:
        print("sensitivity control (perturbed g(1000)=27 rejected): OK")
    else:
        raise AssertionError("sensitivity control failed to reject")

    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "g648")
        subprocess.run(["cc", "-O3", "-o", exe,
                        os.path.join(HERE, "g648.c"), "-lm"], check=True)
        out = subprocess.run([exe, str(N)], check=True,
                             capture_output=True, text=True).stdout
    print(out, end="")
    table = {}
    maxratio = None
    for line in out.splitlines():
        if line.startswith("g("):
            n = int(line[2:line.index(")")])
            table[n] = int(line.split("=")[1])
        elif line.startswith("N="):
            parts = line.split()
            table[int(parts[0][2:])] = int(parts[1].split("=")[1])
            maxratio = float(parts[2].split("=")[1])
            maxn = int(parts[4].split("=")[1])
    check_table(table, PUBLISHED, "C published")
    if not quick:
        check_table(table, NEW, "C new")
    assert maxratio is not None and abs(maxratio - MAXRATIO) < 1e-12, maxratio
    assert maxn == MAXRATIO_N, maxn
    for n, g in sorted({**PUBLISHED, **NEW}.items()):
        if n <= N:
            print(f"  g({n}) = {g}   ratio = "
                  f"{g / math.sqrt(n / math.log(n)):.9f}")
    print(f"max ratio {maxratio:.12f} at n={maxn} "
          f"({'quick: to 5*10^7' if quick else 'to 10^9'}): OK")
    print("PASS")


if __name__ == "__main__":
    main()
