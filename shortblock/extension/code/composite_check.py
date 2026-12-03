"""
Composite separations d in [lo, hi].

A repeated pair at composite separation d with shared largest prime q (q | d, q < d) is
(q*u, q*(u+h)), h = d/q, u and u+h q-smooth.  With g = gcd-part, u = g*x, u + h = g*(x+h'),
h' = h/g, x and x+h' coprime and q-smooth, g q-smooth.  Complete sources:
  h' = 1   consecutive q-smooth pairs          (complete Pell sweep, T records)
  h' = 2   odd x with x, x+2 q-smooth          (same sweep, even X = x+1, E records)
  h' >= 3  primitive S-unit triples from a von Kanel-Matschke row (row 16, primes <= 53, for d <= 162)
q = 2 is impossible in one gap (two powers of two straddle a prime, Bertrand).

Each candidate is classified: lower member prime / prime strictly inside / same gap.
Same-gap pairs are matched against the census (all gaps below 1e15 admit minimal repair) and
against the separation-100 catalogue (Theorem 1 certifies those whole gaps).

usage: python3 composite_check.py sweep.txt vkm_row.txt short_pairs.csv census.csv lo hi
"""
import sys, csv, re
import gmpy2

PSI13 = 3317044064679887385961981
BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]


def mr_proof(n):
    """Deterministic strong MR (bases 2..41); a proof of primality for n < PSI13."""
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    if n >= PSI13:
        return None
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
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


PR = primes_upto(200)


def smooth(n, q):
    if n < 1:
        return False
    for p in PR:
        if p > q:
            break
        while n % p == 0:
            n //= p
        if n == 1:
            return True
    return n == 1


def pf(n):
    return [p for p in PR if n % p == 0]


def load_sweep(path):
    T, E = [], []
    for line in open(path):
        k, v = line.split()
        (T if k == 'T' else E).append(int(v))
    return sorted(T), sorted(E)


VKM_BOUND = None   # largest prime of the S-unit table, read from its header


def load_vkm(path, amax=210):
    """Primitive triples a + b = c, a <= b, from a von Kanel-Matschke row.  Only triples with
    a <= amax can have a summand equal to h' (h' <= d/3 <= 70 for d <= 210), so only those are kept."""
    global VKM_BOUND
    out, total = [], 0
    for line in open(path):
        if line.startswith('#'):
            m = re.search(r'rad\(abc\) \| ([\d*]+)', line)
            if m:
                VKM_BOUND = max(int(t) for t in m.group(1).split('*'))
            m = re.search(r'contains (\d+) triples', line)
            if m:
                expected = int(m.group(1))
            continue
        if not line.strip():
            continue
        body = line.split(':', 1)[1].split('(')[0]          # "rad: a + b = c (quality)"
        lhs, rhs = body.split('=')
        a, b = (int(t) for t in lhs.split('+'))
        c = int(rhs)
        assert a + b == c and a <= b
        total += 1
        if a <= amax:
            out.append((a, b, c))
    assert VKM_BOUND is not None and total == expected, 'unexpected S-unit table format or truncated file'
    return out


def primitive_solutions(hp, q, T, E, vkm):
    if hp == 1:
        return [(b, b + 1) for b in T if smooth(b, q) and smooth(b + 1, q)]
    if hp == 2:
        return [(X - 1, X + 1) for X in E if smooth(X - 1, q) and smooth(X + 1, q)]
    assert hp <= 210 and q <= VKM_BOUND and all(p <= VKM_BOUND for p in pf(hp)), \
        f'(q={q}, h={hp}) needs an S-unit table through a larger prime than {VKM_BOUND}'
    sols = set()
    for a, b, c in vkm:
        if a == hp:
            sols.add((b, c))
        if b == hp:
            sols.add((a, c))
    return sorted((x, z) for x, z in sols if smooth(x, q) and smooth(z, q))


def main():
    sweep, vkmpath, shortpath, censuspath = sys.argv[1:5]
    lo, hi = int(sys.argv[5]), int(sys.argv[6])
    T, E = load_sweep(sweep)
    vkm = load_vkm(vkmpath)
    short_gaps = {(int(r['left_prime']), int(r['right_prime'])) for r in csv.DictReader(open(shortpath))}
    census_gaps = {(int(r['left_prime']), int(r['right_prime'])) for r in csv.DictReader(open(censuspath))}
    print(f'sources: {len(T)} consecutive pairs, {len(E)} even-X records, {len(vkm)} triples')
    flagged = []
    maxval = 0
    for d in range(lo, hi + 1):
        ps = pf(d)
        if ps == [d]:
            continue
        tot = Counter = {'cand': 0, 'lowprime': 0, 'sep': 0, 'same': 0}
        same_list = []
        byq = {}
        for q in ps:
            if q == 2:
                byq[q] = 0
                continue
            h = d // q
            cands = set()
            for hp in [k for k in range(1, h + 1) if h % k == 0]:
                g = h // hp
                if not smooth(g, q):
                    continue
                for x, z in primitive_solutions(hp, q, T, E, vkm):
                    m1 = q * g * x
                    assert q * g * z == m1 + d
                    cands.add(m1)
            byq[q] = len(cands)
            for m1 in sorted(cands):
                m2 = m1 + d
                maxval = max(maxval, m2)
                tot['cand'] += 1
                if gmpy2.is_prime(m1):
                    assert mr_proof(m1) is not False
                    tot['lowprime'] += 1
                    continue
                w = next((t for t in range(m1 + 1, m2) if gmpy2.is_prime(t)), None)
                if w is not None:
                    pr = mr_proof(w)
                    assert pr is not False
                    if pr is None:
                        flagged.append(('witness above deterministic range', d, q, m1, w))
                    tot['sep'] += 1
                    continue
                tot['same'] += 1
                L = m1 - 1
                while not gmpy2.is_prime(L):
                    L -= 1
                R = m2 + 1
                while not gmpy2.is_prime(R):
                    R += 1
                cert = ('census<1e15' if L < 10 ** 15 and (L, R) in census_gaps else
                        'Theorem 1 gap' if (L, R) in short_gaps else 'GAP_REPAIR NEEDED')
                if cert == 'GAP_REPAIR NEEDED':
                    flagged.append(('same-gap pair above 1e15 outside the catalogues: check with gap_repair.py', d, q, m1, (L, R)))
                same_list.append((q, m1, L, R, cert))
        print(f'd={d:3d} ({"*".join(map(str, ps))}): candidates {tot["cand"]:5d} by q {byq}  '
              f'lower prime {tot["lowprime"]}, separated {tot["sep"]}, same gap {tot["same"]}')
        for s in same_list:
            print(f'      same gap: q={s[0]} lower={s[1]} gap=({s[2]},{s[3]}) -> {s[4]}')
    print(f'largest upper endpoint tested: {maxval}')
    print('flags:', flagged if flagged else 'none')


if __name__ == '__main__':
    main()
