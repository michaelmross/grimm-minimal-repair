"""
Direct minimal-repair check of one prime gap (L, R).

Every interior integer is factored completely.  Minimal repair exists iff the bipartite graph
member n -> {P(n)} u (primes(n) minus P(G)) has a perfect matching (a matching that leaves a
class prime unused can be re-routed to use it, so every class keeps one representative).

usage: python3 gap_repair.py L R
"""
import sys
from collections import defaultdict
import gmpy2
from sympy import factorint


def main():
    L, R = int(sys.argv[1]), int(sys.argv[2])
    assert gmpy2.is_prime(L) and gmpy2.is_prime(R) and L < 3 * 10 ** 23 and R < 3 * 10 ** 23
    members = list(range(L + 1, R))
    assert not any(gmpy2.is_prime(n) for n in members)   # MR 'composite' verdicts are certain
    fac = {n: factorint(n) for n in members}
    for n, f in fac.items():
        prod = 1
        for p, e in f.items():
            assert gmpy2.is_prime(p)
            prod *= p ** e
        assert prod == n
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
