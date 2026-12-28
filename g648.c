/* Erdős #648: exact g(N) for N up to 10^9.
   g(n) = max t such that 2 <= a_1 < ... < a_t < n and the greatest
   prime factors P(a_i) strictly decrease.
   Method: segmented sieve gives P(m) for every m < N in blocks;
   patience sorting maintains tails[k] = the largest possible last
   value P(a_{k+1}) of a valid sequence of length k+1 seen so far.
   tails is strictly decreasing; for x = P(m) the best length ending
   at m is 1 + #{k : tails[k] > x}, found by binary search.
   Usage: ./g648 [N]   (default 1000000000) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

static const struct { uint64_t n; } CHECKPOINTS[] = {
    {1000},{2048},{10000},{65536},{1000000},{10000000},{33554432},
    {50000000},{100000000},{200000000},{500000000},{1000000000ULL}
};

int main(int argc, char **argv) {
    uint64_t N = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000000ULL;
    if (N < 3 || N > 4000000000ULL) { fprintf(stderr, "bad N\n"); return 2; }

    /* primes up to sqrt(N) by a plain sieve */
    uint64_t sq = (uint64_t)sqrt((double)N) + 1;
    char *comp = calloc(sq + 1, 1);
    uint32_t *primes = malloc((sq + 1) * sizeof(uint32_t));
    int np = 0;
    for (uint64_t i = 2; i <= sq; i++) if (!comp[i]) {
        primes[np++] = (uint32_t)i;
        if (i * i <= sq) for (uint64_t j = i * i; j <= sq; j += i) comp[j] = 1;
    }

    const uint32_t B = 1u << 20;
    uint32_t *resid = malloc(B * sizeof(uint32_t));
    uint32_t *gpf   = malloc(B * sizeof(uint32_t));
    uint32_t *tails = malloc(1000000 * sizeof(uint32_t));
    int len = 0;
    double bestratio = 0; uint64_t bestn = 0; int bestg = 0;
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);

    for (uint64_t L = 2; L < N; L += B) {
        uint64_t R = L + B; if (R > N) R = N;
        uint32_t sz = (uint32_t)(R - L);
        for (uint32_t i = 0; i < sz; i++) { resid[i] = (uint32_t)(L + i); gpf[i] = 1; }
        /* divide out every prime p <= sqrt(N); afterwards resid is 1
           or a prime > sqrt(N) (a product of two such would exceed N),
           and gpf holds the largest prime factor <= sqrt(N). */
        for (int pi = 0; pi < np; pi++) {
            uint64_t p = primes[pi];
            uint64_t start = (L + p - 1) / p * p;
            for (uint64_t m = start; m < R; m += p) {
                uint32_t idx = (uint32_t)(m - L);
                uint32_t r = resid[idx] / (uint32_t)p; /* p divides resid */
                while (r % p == 0) r /= (uint32_t)p;
                resid[idx] = r; gpf[idx] = (uint32_t)p;
            }
        }
        for (uint32_t i = 0; i < sz; i++) {
            uint32_t x = resid[i] > 1 ? resid[i] : gpf[i]; /* P(L+i) */
            /* K = first index with tails[K] <= x (tails decreasing) */
            int lo = 0, hi = len;
            while (lo < hi) { int mid = (lo + hi) / 2;
                              if (tails[mid] > x) lo = mid + 1; else hi = mid; }
            int K = lo;
            if (K == len) {
                tails[len++] = x;
                uint64_t n = L + i + 1;
                double ratio = len / sqrt((double)n / log((double)n));
                if (ratio > bestratio) { bestratio = ratio; bestn = n; bestg = len; }
            } else if (x > tails[K]) tails[K] = x;
            uint64_t n = L + i + 1;
            for (size_t c = 0; c < sizeof(CHECKPOINTS)/sizeof(*CHECKPOINTS); c++)
                if (n == CHECKPOINTS[c].n)
                    printf("g(%llu)=%d\n", (unsigned long long)n, len);
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    printf("N=%llu g(N)=%d maxratio=%.12f at n=%llu g=%d time=%.2fs\n",
           (unsigned long long)N, len, bestratio,
           (unsigned long long)bestn, bestg, el);
    return 0;
}
