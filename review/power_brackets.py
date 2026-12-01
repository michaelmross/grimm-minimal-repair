"""Independent check of the power-of-two bracket claim (BPSW-probable endpoints).

For 2 <= j <= 1345: nearest probable primes a < 2^j < b, width b-a <= 6458,
and no repeated largest prime factor among the (b-a-2)-smooth interior members.
"""
import sys
from math import isqrt

import gmpy2


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(n + 1) if s[i]]


PR = small_primes(7000)
lo, hi = int(sys.argv[1]), int(sys.argv[2])
widest = (0, 0)
smooth_total = 0
for j in range(lo, hi + 1):
    c = gmpy2.mpz(2) ** j
    a = gmpy2.prev_prime(c) if j > 2 else gmpy2.mpz(3)
    b = gmpy2.next_prime(c)
    assert gmpy2.is_strong_bpsw_prp(a) and gmpy2.is_strong_bpsw_prp(b)
    w = int(b - a)
    if w > widest[0]:
        widest = (w, j)
    assert w <= 6458, (j, w)
    n = w - 1
    D = w - 2
    start = a + 1
    res = [start + i for i in range(n)]
    big = [1] * n
    for p in PR:
        if p > D:
            break
        off = int((-start) % p)
        for i in range(off, n, p):
            big[i] = p
            r = res[i]
            while r % p == 0:
                r //= p
            res[i] = r
    seen = {}
    for i in range(n):
        if res[i] == 1:
            q = big[i]
            assert q not in seen, ("REPEAT", j, q, seen.get(q), i)
            seen[q] = i
            smooth_total += 1
print(f"j={lo}..{hi}: PASS, widest {widest[0]} at j={widest[1]}, smooth rows {smooth_total}")
