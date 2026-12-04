"""
Direct minimal-repair check of one prime gap (L, R).

Every interior integer is factored completely.  The endpoints and every prime factor are proved
prime by strong Miller-Rabin to the bases 2..41, which is a proof below 3,317,044,064,679,887,385,961,981
(Sorenson-Webster); the bound is asserted.  Minimal repair exists iff the bipartite graph
member n -> {P(n)} u (primes(n) minus P(G)) has a perfect matching (a matching that leaves a
class prime unused can be re-routed to use it, so every class keeps one representative).

usage: python3 gap_repair.py L R
"""
import sys
from collections import defaultdict
import gmpy2
from sympy import factorint

PSI13 = 3317044064679887385961981
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def mr13(n):
    """Deterministic strong Miller-Rabin to the 13 bases: a proof of primality for n < PSI13."""
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    assert n < PSI13, 'outside deterministic Miller-Rabin range'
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


def main():
    L, R = int(sys.argv[1]), int(sys.argv[2])
    assert mr13(L) and mr13(R)
    members = list(range(L + 1, R))
    assert not any(gmpy2.is_prime(n) for n in members)   # MR 'composite' verdicts are certain
    fac = {n: factorint(n) for n in members}
    for n, f in fac.items():
        prod = 1
        for p, e in f.items():
            assert mr13(p)
            prod *= p ** e
        assert prod == n and sum(f.values()) >= 2
    P = {n: max(f) for n, f in fac.items()}
    classes = defaultdict(list)
    for n in members:
        classes[P[n]].append(n)
    PG = set(P.values())
    rep = {q: v for q, v in classes.items() if len(v) > 1}
    print(f'gap ({L}, {R}): {len(members)} composites, {len(PG)} distinct largest primes, '
          f'needed changes {len(members) - len(PG)}')
    for q, v in sorted(rep.items()):
        print(f'  class {q}: ' + ', '.join(f'{n} = ' + '*'.join(f'{p}^{e}' if e > 1 else str(p)
                                                               for p, e in sorted(fac[n].items())) for n in v))
    adj = {n: [P[n]] + sorted(p for p in fac[n] if p not in PG) for n in members}
    match = {}                                            # prime -> member

    def augment(n, seen):
        for p in adj[n]:
            if p in seen:
                continue
            seen.add(p)
            if p not in match or augment(match[p], seen):
                match[p] = n
                return True
        return False

    sys.setrecursionlimit(10000)
    ok = all(augment(n, set()) for n in members)
    assign = {n: p for p, n in match.items()}
    # re-route so every class prime is used
    for q, v in classes.items():
        if q not in match:
            n = v[0]
            del match[assign[n]]
            match[q] = n
            assign[n] = q
    changes = [(n, assign[n]) for n in members if assign[n] != P[n]]
    print(f'perfect matching: {ok}; changes: {len(changes)} -> ' +
          ', '.join(f'{n}->{p}' for n, p in changes))
    print('MINIMAL REPAIR OK' if ok and len(changes) == len(members) - len(PG) else 'FAIL')
    for n in members:
        q = P[n]
        if len(classes[q]) == 1 and q < 200:
            print(f'  note: smooth singleton {n} has P = {q}')


if __name__ == '__main__':
    main()
