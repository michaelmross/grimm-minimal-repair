"""
Merge and validate the parts of a pell_sweep run.

Checks: every part j/k has a summary with the same Q and cap; kernels add up to 2^pi(Q) - 1;
no record appears twice; every T record b has b(b+1) Q-smooth and every E record X has X^2 - 1
Q-smooth.  Then it writes
  s<Q>.txt              merged T/E records (input format for pair_check.py, composite_check.py)
  smooth<Q>_pairs.txt   sorted lower members b, one per line
  smooth<Q>_evenX.txt   sorted even X
with numerical SHA-256 digests, and compares the count at every prime <= Q with OEIS A002071
(unconditional through 109; Brown's and Troisi's abc-conditional values for 113..151).
If smooth109_pairs.txt is present, the 109-smooth subset must equal it exactly.

usage: python3 merge_sweep.py Q RUNDIR PARTS [smooth109_pairs.txt]
"""
import sys, glob, os, re, hashlib

A002071 = [1, 4, 10, 23, 40, 68, 108, 167, 241, 345, 482, 653, 869, 1153, 1502, 1930, 2454, 3106,
           3896, 4839, 6040, 7441, 9179, 11134, 13374, 16167, 19507, 23367, 27949,
           33233, 39283, 46166, 54150, 63428, 74007, 86125]      # n = 1..36; n >= 30 abc-conditional


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def largest_pf_le(n, plist):
    """largest prime factor of n if n is plist-smooth, else None"""
    big = 1
    for p in plist:
        if n % p == 0:
            big = p
            while n % p == 0:
                n //= p
        if n == 1:
            return big
    return big if n == 1 else None


def main():
    Q, rundir, parts = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    ref109 = sys.argv[4] if len(sys.argv) > 4 else None
    P = primes_upto(Q)
    totals = {}
    for j in range(parts):
        fn = os.path.join(rundir, f's{Q}.p{j}of{parts}.summary')
        if not os.path.exists(fn):
            sys.exit(f'part {j}/{parts} is missing or incomplete: rerun it')
        kv = dict(re.findall(r'(\w+)=([\w./]+)', open(fn).read()))
        assert int(kv['Q']) == Q and kv['part'] == f'{j}/{parts}', fn
        totals.setdefault('cap', kv['cap'])
        assert kv['cap'] == totals['cap'], 'parts were run with different caps'
        for k in ('kernels', 'convergents', 'period_below_cap', 'ambiguous', 'twin_records', 'even_records'):
            totals[k] = totals.get(k, 0) + int(kv[k])
        totals['seconds'] = totals.get('seconds', 0.0) + float(kv['seconds'])
    expect = 2 ** len(P) - 1
    assert totals['kernels'] == expect, f"kernels {totals['kernels']} != 2^{len(P)}-1"
    T, E = [], []
    for fn in glob.glob(os.path.join(rundir, f's{Q}.p*of{parts}.t*')):
        for line in open(fn):
            k, v = line.split()
            (T if k == 'T' else E).append(int(v))
    assert len(T) == totals['twin_records'] and len(E) == totals['even_records'], 'record count mismatch: incomplete parts or stale .t files from an earlier run'
    assert len(set(T)) == len(T) and len(set(E)) == len(E), 'duplicate records'
    T.sort(); E.sort()
    lpf = {}
    for b in T:
        a, c = largest_pf_le(b, P), largest_pf_le(b + 1, P)
        assert a is not None and c is not None, f'non-smooth record {b}'
        lpf[b] = max(a, c)
    for X in E:
        assert X % 2 == 0 and largest_pf_le(X - 1, P) and largest_pf_le(X + 1, P), f'bad even record {X}'
    print(f"Q={Q} cap=2^{totals['cap']}: {totals['kernels']} kernels, {totals['convergents']} convergents "
          f"(incl. the cap-crossing step), {totals['period_below_cap']} periods below cap, "
          f"{totals['ambiguous']} exact cap checks, {totals['seconds'] / 3600:.2f} wall-hours summed over parts")
    print(f'{len(T)} consecutive pairs (largest lower member {T[-1]}), {len(E)} even X')
    with open(f's{Q}.txt', 'w') as f:
        f.writelines(f'T {b}\n' for b in T)
        f.writelines(f'E {X}\n' for X in E)
    for name, xs in [(f'smooth{Q}_pairs.txt', T), (f'smooth{Q}_evenX.txt', E)]:
        data = ''.join(f'{x}\n' for x in xs).encode()
        open(name, 'wb').write(data)
        print(f'{name}: {len(xs)} rows, numerical SHA-256 {hashlib.sha256(data).hexdigest()}')
    ok = True
    for i, p in enumerate(P):
        cnt = sum(1 for b in T if lpf[b] <= p)
        if i < len(A002071):
            tag = 'abc-conditional' if i >= 29 else 'unconditional'
            match = cnt == A002071[i]
            ok &= match
            if p >= 101 or not match:
                print(f'  a({i + 1}) at {p}: {cnt}   OEIS {A002071[i]} ({tag}) {"OK" if match else "MISMATCH"}')
        else:
            print(f'  a({i + 1}) at {p}: {cnt}   (no OEIS value)')
    if ref109 and Q >= 109:
        sub = ''.join(f'{b}\n' for b in T if lpf[b] <= 109).encode()
        same = sub == open(ref109, 'rb').read()
        ok &= same
        print(f'109-smooth subset identical to {ref109}: {same}')
    print('VALIDATION PASSED' if ok else 'VALIDATION FAILED: do not use this run')


if __name__ == '__main__':
    main()
