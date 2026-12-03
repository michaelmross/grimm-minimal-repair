#!/usr/bin/env python3
"""
independent_check.py -- a second implementation of Algorithms C, D and E of the note
"Minimal repair of largest prime factors in short blocks: a proof by algorithm".

It was written from the algorithm statements in the note, without reference to
composite_check.py, pair_check.py or gap_repair.py, and shares no code with them.
Every prime it relies on is proved (Miller-Rabin to the 13 prime bases 2..41 below
psi_13, Pocklington with n-1 fully factored above it), and every "no prime here"
verdict is proved by showing each integer composite.

usage (from the repository root):
  python3 -I code/independent_check.py --Q 151 --diameter 162 \
      --pairs data/smooth151_pairs.txt --evenX data/smooth151_evenX.txt \
      --vkm tables/vkm/s-unit-equation/solutions_2_3_5_7_11_13_17_19_23_29_31_37_41_43_47_53.txt \
      --census ../grimm-minimal-repair/census/collisions_below_1e15.csv \
      --short ../grimm-minimal-repair/shortblock/short_pairs.csv

Needs gmpy2 and sympy (sympy only to factor integers; each factor is proved prime here).
"""
import argparse
import csv
import math
import re
import sys
import time

import gmpy2
from gmpy2 import mpz
from sympy import factorint

sys.setrecursionlimit(10000)
PSI13 = 3317044064679887385961981
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(1000)


def lpf_smooth(m, qmax):
    """Largest prime factor of m >= 1 if m is qmax-smooth, else None."""
    big = 1
    for p in PR:
        if m == 1 or p > qmax:
            break
        if m % p == 0:
            big = p
            m //= p
            while m % p == 0:
                m //= p
    return big if m == 1 else None


def mr13(n):
    n = mpz(n)
    if n < 2:
        return False
    for b in BASES:
        if n % b == 0:
            return n == b
    return all(gmpy2.is_strong_prp(n, b) for b in BASES)


def prove_prime(n):
    n = int(n)
    if n < PSI13:
        return mr13(n)
    if not mr13(n):
        return False
    f = factorint(n - 1)
    if math.prod(p ** e for p, e in f.items()) != n - 1 or not all(prove_prime(r) for r in f):
        return False
    for r in f:                      # Pocklington with F = n - 1 > sqrt(n)
        for a in range(2, 2000):
            if pow(a, n - 1, n) != 1:
                return False
            if math.gcd(pow(a, (n - 1) // r, n) - 1, n) == 1:
                break
        else:
            return False
    return True


def proved_composite(n):
    n = mpz(n)
    for p in PR[:60]:
        if n % p == 0:
            return n != p
    for b in BASES:                  # a failed strong test proves compositeness
        if not gmpy2.is_strong_prp(n, b):
            return True
    return n >= PSI13 and any(1 < r < n for r in factorint(int(n)))


def prime_between(lo, hi):
    """A proved prime strictly between lo and hi, or None once every integer there is proved composite."""
    p = gmpy2.next_prime(lo)
    if p < hi:
        if not prove_prime(p):
            sys.exit(f"could not prove {p} prime")
        return int(p)
    if not all(proved_composite(m) for m in range(lo + 1, hi)):
        sys.exit(f"could not prove ({lo}, {hi}) prime-free")
    return None


def enclosing_gap(lo, hi):
    p, pp = int(gmpy2.prev_prime(lo)), int(gmpy2.next_prime(hi))
    if not (prove_prime(p) and prove_prime(pp)
            and all(proved_composite(m) for m in list(range(p + 1, lo + 1)) + list(range(hi, pp)))):
        sys.exit(f"could not certify the gap around ({lo}, {hi})")
    return p, pp


def load_list(path):
    return sorted(int(line.split()[0]) for line in open(path) if line.strip())


def main():
    ap = argparse.ArgumentParser(description="Algorithms C, D, E of the minimal-repair note, reimplemented")
    ap.add_argument("--Q", type=int, required=True, help="the list is the complete Q-smooth list")
    ap.add_argument("--diameter", type=int, required=True)
    ap.add_argument("--dmin", type=int, default=101, help="smallest separation not covered by (I1)")
    ap.add_argument("--pairs", required=True, help="all b >= 1 with b(b+1) Q-smooth, one per line")
    ap.add_argument("--evenX", required=True, help="all even X with X^2-1 Q-smooth, one per line")
    ap.add_argument("--vkm", required=True, help="von Kanel-Matschke S-unit table containing every prime <= diameter/3")
    ap.add_argument("--census", required=True, help="census/collisions_below_1e15.csv")
    ap.add_argument("--short", required=True, help="shortblock/short_pairs.csv (Theorem 1 gaps)")
    a = ap.parse_args()
    D, Q, t0 = a.diameter, a.Q, time.time()
    say = lambda *x: print(*x, flush=True)

    L = load_list(a.pairs)
    EX = load_list(a.evenX)
    PL = {b: max(lpf_smooth(b, Q) or 10 ** 9, lpf_smooth(b + 1, Q) or 10 ** 9) for b in L}
    PX = {X: max(lpf_smooth(X - 1, Q) or 10 ** 9, lpf_smooth(X + 1, Q) or 10 ** 9) for X in EX}
    if max(PL.values()) > Q or max(PX.values()) > Q or any(X % 2 for X in EX):
        sys.exit("a list entry is not Q-smooth, or an X is odd")
    say(f"lists: {len(L)} consecutive {Q}-smooth pairs, {len(EX)} even X")

    hmax = D // 3
    rx = re.compile(r"^\d+: (\d+) \+ (\d+) = (\d+)")
    vk, ntrip, Svkm = {}, 0, None
    for line in open(a.vkm):
        if line.startswith("#  - rad(abc) |"):
            Svkm = max(int(x) for x in re.findall(r"\d+", line.split("|")[1]))
        m = rx.match(line)
        if m:
            ntrip += 1
            x, y, z = int(m[1]), int(m[2]), int(m[3])
            if x <= hmax:
                vk.setdefault(x, []).append((y, z))
            if y <= hmax and y != x:
                vk.setdefault(y, []).append((x, z))
    if Svkm is None or Svkm < max(p for p in PR if p <= hmax):
        sys.exit("the S-unit table must contain every prime up to diameter/3")
    say(f"S-unit table: {ntrip} triples, primes up to {Svkm}")
    census = {}
    for r in csv.DictReader(open(a.census)):
        census.setdefault((int(r["left_prime"]), int(r["right_prime"])), set()).add(
            (int(r["first_member"]), int(r["second_member"])))
    short = {(int(r["left_prime"]), int(r["right_prime"])) for r in csv.DictReader(open(a.short))}

    # Algorithm C: composite separations
    say(f"\nAlgorithm C: composite separations {a.dmin}..{D}")
    tot = {"candidates": 0, "lower prime": 0, "separated": 0, "same gap": 0}
    same = []
    for d in range(a.dmin, D + 1):
        if gmpy2.is_prime(d):
            continue
        cnt = {"candidates": 0, "lower prime": 0, "separated": 0, "same gap": 0}
        for q in [p for p in PR if 2 < p < d and d % p == 0]:
            if q > Q or q > 97:
                sys.exit(f"q = {q} exceeds the list")       # cannot happen for d <= 194
            h = d // q
            for hp in [e for e in range(1, h + 1) if h % e == 0]:
                g = h // hp
                if lpf_smooth(g, q) is None:
                    continue
                if hp == 1:
                    xs = [b for b in L if PL[b] <= q]
                elif hp == 2:
                    xs = [X - 1 for X in EX if PX[X] <= q]
                else:
                    xs = [x for x, z in vk.get(hp, []) if lpf_smooth(x, q) and lpf_smooth(z, q)]
                for x in xs:
                    u = g * x
                    n1, n2 = q * u, q * (u + h)
                    cnt["candidates"] += 1
                    if prove_prime(n1):
                        cnt["lower prime"] += 1
                    elif prime_between(n1, n2):
                        cnt["separated"] += 1
                    else:
                        cnt["same gap"] += 1
                        same.append((d, q, hp, n1, n2, enclosing_gap(n1, n2)))
        say(f"  d={d}: " + ", ".join(f"{k} {v}" for k, v in cnt.items()))
        for k in tot:
            tot[k] += cnt[k]
    say("  total: " + ", ".join(f"{k} {v}" for k, v in tot.items()))
    need_E = []
    for d, q, hp, n1, n2, (p, pp) in same:
        if (n1, n2) in census.get((p, pp), set()):
            how = "gap below 1e15, pair in the census (I2)"
        elif p < 10 ** 15:
            how = "gap below 1e15 (I2)"
        elif (p, pp) in short:
            how = "gap with a repeated pair at separation <= 100 (I1)"
        else:
            how = "above 1e15: Algorithm E"
            need_E.append((p, pp))
        say(f"  same gap: d={d} q={q} h'={hp} ({n1}, {n2}) in ({p}, {pp}): {how}")

    # Algorithm D: two classes at prime separations
    primes = [p for p in PR if a.dmin <= p <= D]
    if primes and max(primes[:-1], default=0) > Q:
        sys.exit("an anchor prime exceeds Q: the list does not reach this diameter")
    npat, member, inside, bad, top = 0, 0, 0, [], 0
    for i, q1 in enumerate(primes[:-1]):
        L1 = [b for b in L if PL[b] <= q1]
        for q2 in primes[i + 1:]:
            lo, hi = q2 - D, D - q1
            for b1 in L1:
                m1 = q1 * b1
                for delta in range(lo + ((m1 - lo) % q2), hi + 1, q2):
                    if delta in (0, q2 - q1):
                        continue
                    b2 = (m1 - delta) // q2
                    if b2 < 1 or lpf_smooth(b2, q2) is None or lpf_smooth(b2 + 1, q2) is None:
                        continue
                    npat += 1
                    mem = (m1, m1 + q1, q2 * b2, q2 * b2 + q2)
                    top = max(top, max(mem))
                    if any(prove_prime(x) for x in mem):
                        member += 1
                    elif prime_between(min(mem), max(mem)):
                        inside += 1
                    else:
                        bad.append((q1, q2, b1, b2))
    npairs = len(primes) * (len(primes) - 1) // 2
    say(f"\nAlgorithm D: diameter {D}, {npairs} prime pairs, {npat} patterns: prime member {member}, "
        f"prime inside {inside}, no prime {len(bad)}; largest member {top}")
    for x in bad:
        say(f"  NO PRIME: q1={x[0]} q2={x[1]} b1={x[2]} b2={x[3]}")

    # Algorithm E: direct repair of the gaps above 1e15
    say("\nAlgorithm E:")
    okE = True
    for p, pp in sorted(set(need_E)):
        facs = {}
        for n in range(p + 1, pp):
            f = factorint(n)
            if math.prod(r ** e for r, e in f.items()) != n or not all(prove_prime(r) for r in f) or sum(f.values()) < 2:
                sys.exit(f"factorization of {n} failed")
            facs[n] = f
        P = {n: max(f) for n, f in facs.items()}
        PG = set(P.values())
        adj = {n: [P[n]] + sorted(r for r in facs[n] if r not in PG) for n in facs}
        owner = {}

        def aug(n, seen):
            for r in adj[n]:
                if r not in seen:
                    seen.add(r)
                    if r not in owner or aug(owner[r], seen):
                        owner[r] = n
                        return True
            return False

        matched = all(aug(n, set()) for n in facs)
        phi = {n: r for r, n in owner.items()}
        for q in PG:                 # give every class prime back to its class (Lemma 1)
            if matched and q not in owner:
                n = next(n for n in facs if P[n] == q)
                phi[n], owner[q] = q, n
        k, s = len(facs), len(PG)
        changes = {n: phi[n] for n in facs if phi.get(n) != P[n]} if matched else {}
        good = matched and len(set(phi.values())) == k and all(n % phi[n] == 0 for n in facs) and len(changes) == k - s
        okE &= good
        rep = {q: [n for n in facs if P[n] == q] for q in PG if sum(P[n] == q for n in facs) > 1}
        say(f"  ({p}, {pp}): k={k}, s={s}, repeated {rep}, changes {changes}: "
            + ("MINIMAL REPAIR OK" if good else "FAILED"))

    closed = not bad and okE
    say(f"\nRESULT: {'all cases closed' if closed else 'OPEN CASES REMAIN'} at diameter {D}")
    print(f"({time.time() - t0:.0f} s)", file=sys.stderr)
    return 0 if closed else 1


if __name__ == "__main__":
    sys.exit(main())
