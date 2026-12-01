"""Spot checks of explicit claims in the paper, plus negative tests of indep_verify.

Usage: python3 spot_checks.py
Checks: the 24..28 example; the two-change gap (265621, 265703); the gaps straddling
10^13, 10^14, 10^15; the count of 91 candidates whose lower member is the prime q;
and that indep_verify rejects a bad endpoint, an interior prime and an infeasible class structure.
Requires: gmpy2, and indep_verify.py in the same folder.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gmpy2  # noqa: E402

from indep_verify import analyze_gap, isprime, minimal_repair  # noqa: E402


def factor(n):
    """Trial division; only used on small inputs here."""
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def lpf(n):
    return max(factor(n))


print("24..28 largest prime factors:", [lpf(m) for m in range(24, 29)])

lp, rp = 265621, 265703
classes, facmap, D = analyze_gap(lp, rp)
rep = {q: ms for q, ms in classes.items() if len(ms) > 1}
r, ok = minimal_repair(classes, facmap)
print(f"gap ({lp}, {rp}): repeated classes {rep}, r(G) = {r}, minimal repair holds: {ok}")
print("  11 is a largest prime factor in the gap:", 11 in classes,
      "| 5 is a largest prime factor in the gap:", 5 in classes)
for m in (265639, 265650, 265680, 265696):
    print("  ", m, "=", factor(m))

print("Negative tests:")
for bad in [(265621, 265705), (265619, 265703)]:
    try:
        analyze_gap(*bad)
        print("  NOT CAUGHT", bad)
    except AssertionError as e:
        print("  rejected", bad, "->", str(e)[:50])
print("  fabricated pair competing for no outside prime ->",
      minimal_repair({3: [24, 27], 5: [25, 125]}, {24: [2, 3], 27: [3], 25: [5], 125: [5]}))

print("Range cuts (gap containing 10^k; members smooth up to the interior diameter D):")
for k in (13, 14, 15):
    c = 10**k
    left, right = int(gmpy2.prev_prime(c)), int(gmpy2.next_prime(c))
    assert isprime(left) and isprime(right)
    classes, facmap, D = analyze_gap(left, right)
    smooth = sorted(m for ms in classes.values() for m in ms)
    print(f"  10^{k}: gap (10^{k}{left - c:+d}, 10^{k}{right - c:+d}), D = {D},"
          f" smooth members at offsets {[m - c for m in smooth]}")

count = 0
for q in [p for p in range(3, 98) if all(p % d for d in range(2, p))]:
    hmax = 100 // q if q <= 31 else (2 if q <= 47 else 1)
    count += sum(1 for h in range(1, hmax + 1) if lpf(1 + h) <= q)
print("Candidates whose lower member is the prime q:", count)
