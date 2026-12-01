// Direct segmented largest-prime-factor sieve: list every prime gap below N
// containing two composites with the same largest prime factor.
// Output lines: left right q u v
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define QMAX 4096
#define SEG (1u << 22)

int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10);
    uint64_t R = (uint64_t)sqrtl((long double)N) + 2;
    char *isc = calloc(R + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (R + 1));
    size_t np = 0;
    for (uint64_t i = 2; i <= R; i++) {
        if (!isc[i]) { pr[np++] = (uint32_t)i; for (uint64_t j = i * i; j <= R; j += i) isc[j] = 1; }
    }
    uint64_t *rem = malloc(sizeof(uint64_t) * SEG);
    uint32_t *big = malloc(sizeof(uint32_t) * SEG);
    uint64_t last_seen[QMAX + 1];
    memset(last_seen, 0, sizeof last_seen);
    uint64_t last_prime = 2;
    // pending collisions in the current gap
    uint64_t pend[64][3]; int npend = 0;
    uint64_t maxgap = 0;
    for (uint64_t lo = 2; lo < N; lo += SEG) {
        uint64_t hi = lo + SEG; if (hi > N + 2000) hi = N + 2000; // run past N to close last gap
        uint64_t len = hi - lo;
        for (uint64_t i = 0; i < len; i++) { rem[i] = lo + i; big[i] = 1; }
        for (size_t k = 0; k < np; k++) {
            uint64_t p = pr[k];
            if (p * p >= hi) break;
            uint64_t s = (lo + p - 1) / p * p;
            for (uint64_t m = s; m < hi; m += p) {
                uint64_t i = m - lo, r = rem[i];
                big[i] = (uint32_t)p;
                do { r /= p; } while (r % p == 0);
                rem[i] = r;
            }
        }
        for (uint64_t i = 0; i < len; i++) {
            uint64_t n = lo + i;
            uint64_t q = rem[i] > 1 ? rem[i] : big[i];
            if (q == n) { // prime
                if (npend) {
                    for (int t = 0; t < npend; t++)
                        printf("%llu %llu %llu %llu %llu\n", (unsigned long long)last_prime,
                               (unsigned long long)n, (unsigned long long)pend[t][0],
                               (unsigned long long)pend[t][1], (unsigned long long)pend[t][2]);
                    npend = 0;
                }
                if (n - last_prime > maxgap) maxgap = n - last_prime;
                last_prime = n;
                if (n >= N) { fprintf(stderr, "maxgap %llu\n", (unsigned long long)maxgap); return 0; }
                continue;
            }
            if (q <= QMAX) {
                if (last_seen[q] > last_prime) {
                    if (npend < 64) { pend[npend][0] = q; pend[npend][1] = last_seen[q]; pend[npend][2] = n; npend++; }
                }
                last_seen[q] = n;
            }
        }
    }
    return 0;
}
