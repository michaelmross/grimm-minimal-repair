"""
For each composite separation d in a range, list the subproblems (q, h') it reduces to and
which complete source covers each.

A repeated pair at separation d with shared largest prime q has the form q*u, q*(u+h), h = d/q,
u and u+h q-smooth.  With g = gcd(u, h) this is a primitive solution of x + h' = z with
h' = h/g, x and z coprime and q-smooth.  Sources:
  h' = 1  consecutive q-smooth pairs (Lehmer/Pell sweep; complete through q = 109 here)
  h' = 2  x^2 - 1 smooth with x even (Luca-Najman through 97; the same Pell sweep beyond)
  h' >= 3 von Kanel-Matschke Table 1 (first n primes, n <= 16, i.e. through 53) when every
          prime of q-smoothness and of h' is <= 53; Table 2 (all S with prod(S) <= 10^7)
          for tiny S; otherwise NEW.
"""
import sys
from math import prod


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def pf(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def source(q, hp, sweep_q):
    if hp == 1:
        return f'twins<= {q}' if q <= sweep_q else f'NEW twins {q}'
    if hp == 2:
        return 'LN' if q <= 97 else (f'sweep-even {q}' if q <= sweep_q else f'NEW P(y^2-1)<={q}')
    S = sorted(set(primes_upto(q)) | set(pf(hp)))
    if max(S) <= 53:
        return f'VKM-T1 n={len(primes_upto(max(S)))}'
    if prod(S) <= 10 ** 7:
        return 'VKM-T2'
    return f'NEW triple q={q} h\'={hp}'


lo, hi, sweep_q = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
needs = {}
for d in range(lo, hi + 1):
    ps = pf(d)
    if ps == [d]:
        continue
    row = []
    for q in ps:
        h = d // q
        for hp in [k for k in range(1, h + 1) if h % k == 0]:
            s = source(q, hp, sweep_q)
            row.append((q, hp, s))
    new = [r for r in row if r[2].startswith('NEW')]
    worst = max((r[2] for r in row if r[2].startswith('VKM-T1')), default='', key=lambda s: int(s.split('=')[1]) if s else 0)
    needs[d] = (row, new, worst)
    tag = 'NEW: ' + '; '.join(f'(q={r[0]},h\'={r[1]})' for r in new) if new else 'covered'
    print(f'{d:4d} = {"*".join(map(str, ps))}: {tag}   max VKM row: {worst or "-"}')
