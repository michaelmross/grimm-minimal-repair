"""Independent re-verification of the census and short-pair tables.

Usage: python3 indep_verify.py census/collisions_below_1e15.csv shortblock/short_pairs.csv

Treats the CSVs purely as data. Primality: gmpy2 strong BPSW (no pseudoprimes below 2^64).
For every listed gap it re-proves the endpoints are consecutive primes, recomputes all
repeated largest-prime-factor classes, and decides minimal repair from scratch by brute
force over the retained member of each repeated class plus bipartite matching. It does
not rely on the recorded replacement, although it also checks that the recorded one is valid.
Requires: gmpy2.
"""
import csv
import sys
from collections import Counter, defaultdict
from itertools import product
from math import isqrt

CENSUS_FIELDS = ("left_prime", "right_prime", "shared_prime", "first_member",
                 "second_member", "changed_member", "replacement_prime")

import gmpy2


def isprime(n):
    if n < 2:
        return False
    if n >= 2**64:
        raise ValueError("outside BPSW-deterministic range")
    return bool(gmpy2.is_strong_bpsw_prp(n)) if n > 3 else n in (2, 3)


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(n + 1) if s[i]]


PR = small_primes(20000)


def analyze_gap(left, right):
    """Return (classes of D-smooth members by LPF, factor lists, D)."""
    assert isprime(left) and isprime(right), ("endpoint not prime", left, right)
    start = left + 1
    n = right - start
    D = n - 1
    res = list(range(start, right))
    fac = [[] for _ in range(n)]
    for p in PR:
        if p > D:
            break
        for i in range((-start) % p, n, p):
            fac[i].append(p)
            while res[i] % p == 0:
                res[i] //= p
    for i in range(n):
        if not fac[i]:
            assert not isprime(start + i), ("interior prime", start + i)
    classes = defaultdict(list)
    for i in range(n):
        if res[i] == 1:
            classes[fac[i][-1]].append(start + i)
    facmap = {start + i: fac[i] for i in range(n) if res[i] == 1}
    return classes, facmap, D


def minimal_repair(classes, facmap):
    """Brute force: choose retained member per repeated class, then match the rest
    to distinct primes outside L. Returns (r, feasible)."""
    L = set(classes)
    rep = {q: ms for q, ms in classes.items() if len(ms) > 1}
    r = sum(len(ms) - 1 for ms in rep.values())
    if r == 0:
        return 0, True
    for keep in product(*[ms for ms in rep.values()]):
        changed = [m for q, ms in rep.items() for m in ms if m not in keep]
        opts = [[p for p in facmap[m] if p not in L] for m in changed]
        if any(not o for o in opts):
            continue
        # tiny bipartite matching by DFS
        used = {}

        def aug(i, seen):
            for p in opts[i]:
                if p in seen:
                    continue
                seen.add(p)
                if p not in used or aug(used[p], seen):
                    used[p] = i
                    return True
            return False

        if all(aug(i, set()) for i in range(len(changed))):
            return r, True
    return r, False


def main(census_path, short_path):
    # ---------- census ----------
    with open(census_path, newline="") as f:
        rows = [tuple(int(rec[k]) for k in CENSUS_FIELDS) for rec in csv.DictReader(f)]
    gaps = defaultdict(list)
    for lp, rp, q, a, b, ch, rpl in rows:
        gaps[(lp, rp)].append((q, a, b, ch, rpl))
    nrep = Counter()
    hcount = Counter()
    interior = 0
    both_odd = d_div_u = 0
    qbins = Counter()
    maxq = 0
    longest = (0, None)
    sep100_pairs = set()
    sep100_gaps = set()
    by_range = Counter()
    pairs_by_range = Counter()
    for (lp, rp), recs in sorted(gaps.items()):
        classes, facmap, D = analyze_gap(lp, rp)
        r, ok = minimal_repair(classes, facmap)
        assert ok, ("FAIL", lp, rp)
        rep = {q: sorted(ms) for q, ms in classes.items() if len(ms) > 1}
        declared = {q: sorted((a, b)) for q, a, b, _, _ in recs}
        assert rep == declared, (lp, rp, rep, declared)
        # recorded assignment validity (secondary check)
        L = set(classes)
        reps_used = set()
        for q, a, b, ch, rpl in recs:
            assert ch in (a, b) and ch % rpl == 0 and rpl not in L and rpl not in reps_used
            reps_used.add(rpl)
        nrep[r] += 1
        interior += rp - lp - 1
        rng = 0 if lp < 10**13 else (1 if lp < 10**14 else 2)
        by_range[rng] += 1
        for q, a, b, _, _ in recs:
            h = (b - a) // q
            hcount[h] += 1
            pairs_by_range[rng] += 1
            if a % 2 and b % 2:
                both_odd += 1
            if a % (b - a) == 0:
                d_div_u += 1
            qbins["<=53" if q <= 53 else ("59-97" if q <= 97 else ">=101")] += 1
            maxq = max(maxq, q)
            if b - a <= 100:
                sep100_pairs.add((lp, rp, q, a, b))
                sep100_gaps.add((lp, rp))
        if rp - lp - 1 > longest[0]:
            longest = (rp - lp - 1, lp)
    print("CENSUS gaps:", len(gaps), "repairs:", dict(nrep), "interior ints:", interior)
    print("  by range (gaps):", dict(by_range), " (pairs):", dict(pairs_by_range))
    print("  h counts:", dict(sorted(hcount.items())))
    print("  both-odd pairs:", both_odd, " d|u pairs:", d_div_u)
    print("  q bins:", dict(qbins), " max q:", maxq)
    print("  longest gap with repeat: composites =", longest[0], "left prime =", longest[1])
    print("  separation<=100 below 1e15: pairs", len(sep100_pairs), "gaps", len(sep100_gaps))

    # ---------- short pairs ----------
    srows = list(csv.DictReader(open(short_path)))
    sgaps = defaultdict(list)
    for rec in srows:
        lp, rp, q, a, b, h = (int(rec[k]) for k in
                              ("left_prime", "right_prime", "shared_lpf", "lower", "upper",
                               "cofactor_difference"))
        assert b - a == q * h and b - a <= 100
        sgaps[(lp, rp)].append((q, a, b, h, rec["whole_gap_changes"]))
    sh = Counter()
    above = 0
    nrep_s = Counter()
    for (lp, rp), recs in sorted(sgaps.items()):
        classes, facmap, D = analyze_gap(lp, rp)
        r, ok = minimal_repair(classes, facmap)
        assert ok, ("FAIL short", lp, rp)
        nrep_s[r] += 1
        for q, a, b, h, changes in recs:
            assert sorted(classes[q]) == [a, b] or (a in classes[q] and b in classes[q]), (lp, q)
            sh[h] += 1
            nchanges = len(changes.split())
            assert nchanges == r, (lp, rp, r, changes)
        if lp > 10**15:
            above += 1
    short_below = {(lp, rp, q, a, b) for (lp, rp), recs in sgaps.items() if lp < 10**15
                   for q, a, b, h, _ in recs}
    print("SHORT pairs:", sum(len(v) for v in sgaps.values()), "gaps:", len(sgaps),
          "h:", dict(sorted(sh.items())), "gaps above 1e15:", above, "r(G) dist:", dict(nrep_s))
    print("  short list below 1e15 == census sep<=100 set:", short_below == sep100_pairs)
    top = max(sgaps)
    print("  highest gap:", top, sgaps[top][0][:3])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
