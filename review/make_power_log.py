"""Assemble power_of_two_proofs.tsv from the raw PARI proof log.

Usage: python3 make_power_log.py pari_isprime_raw.log > power_of_two_proofs.tsv

prove_brackets.py proved with PARI isprime that the nearest probable primes below and
above 2^j are prime, logging j, the bracket width and both isprime results. This script
recomputes the nearest probable primes with gmpy2 and checks that the widths agree with
the proved brackets. A proved prime cannot be skipped, so the gmpy2 endpoints lie inside
the proved bracket, and equal widths force identical endpoints. It then redoes the interior
check and writes one row per exponent with both endpoint offsets from 2^j.
Requires: gmpy2.
"""
import sys
from math import isqrt
from multiprocessing import Pool

import gmpy2


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(n + 1) if s[i]]


PR = small_primes(7000)


def check(item):
    j, w_proved, left_ok, right_ok = item
    c = gmpy2.mpz(2) ** j
    a = gmpy2.prev_prime(c) if j > 2 else gmpy2.mpz(3)
    b = gmpy2.next_prime(c)
    w = int(b - a)
    assert w == w_proved, ("width differs from proved bracket", j, w, w_proved)
    D, n, start = w - 2, w - 1, a + 1
    res = [start + i for i in range(n)]
    big = [1] * n
    for p in PR:
        if p > D:
            break
        for i in range(int((-start) % p), n, p):
            big[i] = p
            r = res[i]
            while r % p == 0:
                r //= p
            res[i] = r
    seen = set()
    smooth = 0
    for i in range(n):
        if res[i] == 1:
            assert big[i] not in seen, ("repeated largest prime factor", j, big[i])
            seen.add(big[i])
            smooth += 1
    return j, int(c - a), int(b - c), w, left_ok, right_ok, smooth


def main():
    items = {}
    with open(sys.argv[1]) as f:
        for line in f:
            t = line.split()
            if line.startswith("#") or len(t) != 4:
                continue
            j = int(t[0])
            assert j not in items, ("duplicate exponent", j)
            items[j] = (j, int(t[1]), int(t[2]), int(t[3]))
    assert sorted(items) == list(range(2, 1346)), "exponents 2..1345 must each appear once"
    assert all(v[2] == 1 and v[3] == 1 for v in items.values()), "an endpoint was not proved"
    with Pool(2) as pool:
        rows = pool.map(check, [items[j] for j in sorted(items)], chunksize=8)
    print("# Prime brackets around 2^j, 2 <= j <= 1345.")
    print("# left = 2^j - left_offset and right = 2^j + right_offset are the nearest primes.")
    print("# left_proved / right_proved: PARI 2.19.1 isprime (a primality proof, not a")
    print("# probable-prime test), run via cypari2. smooth_rows counts interior members")
    print("# whose prime factors are all at most the interior diameter width - 2. These rows")
    print("# carry every possible repeated largest prime factor, and none repeats.")
    print("j\tleft_offset\tright_offset\twidth\tleft_proved\tright_proved\tsmooth_rows")
    for r in rows:
        print("\t".join(map(str, r)))
    widest = max(rows, key=lambda r: r[3])
    print(f"# PASS: {len(rows)} brackets, all endpoints proved prime, widest {widest[3]}"
          f" at j = {widest[0]}, {sum(r[6] for r in rows):,} smooth rows, no repeat.")


if __name__ == "__main__":
    main()
