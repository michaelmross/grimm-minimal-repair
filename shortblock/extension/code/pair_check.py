"""
Two-pair exclusion for prime separations.

A repeated pair at prime separation q > 100 has the form (q*b, q*(b+1)) with b, b+1 q-smooth.
For primes q1 < q2 put x1 = q1*b1 (lower end of the q1-pair), x2 = q2*b2, delta = x1 - x2.
Both pairs fit in a block of diameter D  iff  q2 - D <= delta <= D - q1, and the members are
distinct iff delta != 0 and delta != q2 - q1.  The anchor b1 runs over the complete list of
q1-smooth consecutive pairs; b2 is then forced and tested for q2-smoothness directly.

Each surviving four-member pattern is excluded if a member is prime or a prime lies strictly
inside its span.  Primality: strong Miller-Rabin to the 13 prime bases 2..41, which is a proof
for n < 3,317,044,064,679,887,385,961,981 (Sorenson-Webster); the bound is asserted.

usage: python3 pair_check.py twins.txt D [q1,q2,...]
"""
import sys
from collections import Counter, defaultdict

PSI13 = 3317044064679887385961981
BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]


def is_prime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    assert n < PSI13, "outside deterministic Miller-Rabin range"
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def smooth(n, q, plist):
    if n < 1:
        return False
    for p in plist:
        if p > q:
            break
        while n % p == 0:
            n //= p
        if n == 1:
            return True
    return n == 1


def load_twins(path):
    bs = set()
    for line in open(path):
        k, v = line.split()
        if k == 'T':
            bs.add(int(v))
    return sorted(bs)


def check(twins, D, qs, plist, verbose=True):
    qs = sorted(qs)
    lists = {q: [b for b in twins if smooth(b, q, plist) and smooth(b + 1, q, plist)] for q in qs}
    summary = []
    all_ok = True
    for i, q1 in enumerate(qs):
        for q2 in qs[i + 1:]:
            if q2 > D:
                continue
            lo, hi = q2 - D, D - q1
            per_delta = Counter()
            witnesses = []
            for b1 in lists[q1]:
                x1 = q1 * b1
                r = x1 % q2                       # need x1 - delta = 0 mod q2
                d0 = r - ((r - lo) // q2) * q2    # smallest delta >= lo congruent to r
                for delta in range(d0, hi + 1, q2):
                    if delta in (0, q2 - q1):
                        continue
                    x2 = x1 - delta
                    if x2 <= 0:
                        continue
                    b2 = x2 // q2
                    if not (smooth(b2, q2, plist) and smooth(b2 + 1, q2, plist)):
                        continue
                    per_delta[delta] += 1
                    members = sorted({x1, x1 + q1, x2, x2 + q2})
                    lowp = [m for m in members if is_prime(m)]
                    if lowp:
                        witnesses.append((x2, x1, delta, 'member prime', lowp[0]))
                        continue
                    a, z = members[0], members[-1]
                    w = next((t for t in range(a + 1, z) if is_prime(t)), None)
                    if w is None:
                        all_ok = False
                        witnesses.append((x2, x1, delta, 'NO PRIME INSIDE', None))
                    else:
                        witnesses.append((x2, x1, delta, 'interior prime', w))
            n = sum(per_delta.values())
            summary.append((q1, q2, lo, hi, n, per_delta, witnesses))
            if verbose:
                print(f"q1={q1} q2={q2} delta in [{lo},{hi}]  patterns={n}  "
                      f"by delta={dict(sorted(per_delta.items()))}")
    return all_ok, summary, {q: len(v) for q, v in lists.items()}


if __name__ == '__main__':
    path, D = sys.argv[1], int(sys.argv[2])
    qs = [int(t) for t in sys.argv[3].split(',')] if len(sys.argv) > 3 else [p for p in primes_upto(D) if p > 100]
    plist = primes_upto(max(qs))
    twins = load_twins(path)
    ok, summary, sizes = check(twins, D, qs, plist)
    print('list sizes:', sizes)
    tot = sum(s[4] for s in summary)
    bad = [w for s in summary for w in s[6] if w[3] == 'NO PRIME INSIDE']
    print(f'D={D}: {tot} four-member patterns, all excluded: {ok}, unexcluded: {len(bad)}')
    for s in summary:
        for w in s[6]:
            print('  ', s[0], s[1], w)
