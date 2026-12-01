"""Verify the separation-100 classification from the published smooth-number tables.

python verify_short_blocks.py --fetch
python verify_short_blocks.py --data-dir tables --csv short_pairs.csv

The optional download retrieves data from the mathematicians' own websites.
The arithmetic computations require only Python 3.9+ and its standard library.
"""

import argparse
import csv
import hashlib
import re
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd
from pathlib import Path
from urllib.request import urlopen


ABC = "solutions_2_3_5_7_11_13_17_19_23_29_31.txt"
URLS = {
    ABC: "https://bmatschke.github.io/solving-classical-diophantine-equations/"
         "s-unit-equation/" + ABC,
    "oddsort.txt": "https://web.math.pmf.unizg.hr/~fnajman/oddsort.txt",
    "evensort.txt": "https://web.math.pmf.unizg.hr/~fnajman/evensort.txt",
}
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
SMALL_PRIMES = PRIMES[:11]
MR_LIMIT = 318665857834031151167461  # Sorenson and Webster, psi_12; strict
SOURCE_DIGESTS = {
    ABC: "94ca787bf32f69b6de1552b86b55121cc68398cd70f33021d184aef7e4f4eeb2",
    "oddsort.txt": "191fbc87191dbb43fdf49717759f4588678984ef68feb199014e02bd4c4fd650",
    "evensort.txt": "170f5844e80cfc6bcfdb8fff22410eebb33f8b8d8a3ce3cb1fe97988c34d4ca5",
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def locate_table(name, directory, fetch):
    path = directory / name
    if path.is_file():
        return path
    if name == ABC:
        archived = Path(__file__).resolve().parent / "sources" / name
        if archived.is_file():
            return archived
    if not fetch:
        raise FileNotFoundError(f"{path} is missing. Supply it or run with --fetch.")
    directory.mkdir(parents=True, exist_ok=True)
    with urlopen(URLS[name], timeout=90) as response:
        path.write_bytes(response.read())
    return path


def verify_digest(path, canonical_rows):
    digest = hashlib.sha256()
    for row in canonical_rows:
        digest.update((row + "\n").encode("ascii"))
    check(digest.hexdigest() == SOURCE_DIGESTS[path.name],
          f"Published data differ from the audited version of {path.name}")


@lru_cache(maxsize=150000)
def smooth_lpf(n):
    """Largest prime factor if 97-smooth; 1 for n=1; 101 otherwise."""
    largest = 1
    for p in PRIMES:
        if n % p == 0:
            largest = p
            while n % p == 0:
                n //= p
        if n == 1:
            return largest
    return 101


def read_triples(path):
    row_pattern = re.compile(r"\d+:\s*(\d+)\s*\+\s*(\d+)\s*=\s*(\d+)\s*\([\d.]+\)")
    triples = set()
    # The mathematical rows are ASCII. Accept legacy encodings in comment headers.
    for line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        match = row_pattern.fullmatch(line)
        check(match is not None, f"Malformed S-unit row: {line}")
        a, b, c = map(int, match.groups())
        check(0 < a <= b and a+b == c and gcd(a, b) == 1, f"Bad triple {(a,b,c)}")
        check(all(smooth_lpf(x) <= 31 for x in (a,b,c)), f"Nonsmooth triple {(a,b,c)}")
        triples.add((a,b,c))
    check(len(triples) == 44641, "Unexpected number of distinct 31-smooth triples")
    verify_digest(path, (f"{a} {b} {c}" for a,b,c in sorted(triples)))
    return triples


def read_quadratic_table(path, parity, size):
    xs = {int(line) for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip()}
    check(len(xs) == size, f"Unexpected number of distinct solutions in {path.name}")
    for x in xs:
        check(x >= 2 and x % 2 == parity and smooth_lpf(x-1) <= 97
              and smooth_lpf(x+1) <= 97, f"Invalid solution x={x} in {path.name}")
    verify_digest(path, (str(x) for x in sorted(xs)))
    return xs


def seeds_from_triples(triples):
    """For d=q*h<=100 with 3<=q<=31, h has no prime factor above 31."""
    for a, b, c in triples:
        for t, s in {(a,b), (b,a)}:  # h=g*t, lower cofactor=g*s, upper=g*c
            if t > 33:
                continue
            for g in range(1, 33//t+1):
                h = g*t
                u, v = g*s, g*c
                minimum = max(smooth_lpf(u), smooth_lpf(v))
                for q in SMALL_PRIMES[1:]:
                    if q*h <= 100 and q >= minimum:
                        yield q, q*u, q*v


def seeds_from_x(odd, even):
    """For q>=37 only h=1,2 occur. Both parity tables contribute to h=2."""
    for h, xs in ((1,odd), (2,odd|even)):
        for x in xs:
            u = (x-1)//2 if h == 1 else x-1
            v = u+h
            minimum = max(smooth_lpf(u), smooth_lpf(v))
            for q in PRIMES[11:]:
                if q*h <= 100 and q >= minimum:
                    yield q, q*u, q*v


@lru_cache(maxsize=100000)
def is_prime(n):
    check(n < MR_LIMIT, f"Integer outside deterministic primality range: {n}")
    if n < 2:
        return False
    bases = PRIMES[:12]
    for p in bases:
        if n % p == 0:
            return n == p
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for p in bases:
        y = pow(p, d, n)
        if y in (1, n-1):
            continue
        for _ in range(s-1):
            y = y*y % n
            if y == n-1:
                break
        else:
            return False
    return True


def adjacent_prime(n, step):
    v = n + step
    while not is_prime(v):
        v += step
    return v


def certify_gap(left, right):
    """Match the smooth rows, reserving one largest-prime label per class."""
    start, stop = left+1, right
    diameter = stop-start-1
    residual = list(range(start, stop))
    factors = [[] for _ in residual]
    for p in range(2,diameter+1):
        if not is_prime(p):
            continue
        for m in range(start+(-start % p),stop,p):
            i = m-start
            factors[i].append(p)
            while residual[i] % p == 0:
                residual[i] //= p
    # Remaining rows have a private largest factor above the diameter.
    rows = {start+i: fs for i,fs in enumerate(factors) if residual[i] == 1}
    classes = Counter(fs[-1] for fs in rows.values())
    options = {m: [fs[-1]] + [p for p in fs if p not in classes]
               for m, fs in rows.items() if classes[fs[-1]] > 1}
    used = {}

    def augment(row, visited):
        for p in options[row]:
            if p in visited:
                continue
            visited.add(p)
            if p not in used or augment(used[p], visited):
                used[p] = row
                return True
        return False

    for m in sorted(options):
        check(augment(m, set()), f"Matching failed at gap {(left,right)}")
    assigned = {m: p for p,m in used.items()}
    # A matching can leave some preferred label unused. Give it to a row in its class.
    for m in options:
        p = rows[m][-1]
        if p not in assigned.values():
            assigned[m] = p
    changes = [(m,p) for m,p in sorted(assigned.items()) if p != rows[m][-1]]
    check(len(changes) == len(rows)-len(classes), "Incorrect number of changes")
    check(len(set(assigned.values())) == len(assigned), "Duplicate assigned prime")
    return changes


def classify(seeds):
    gaps = defaultdict(list)
    prime_lower = separated = 0
    for q, u, v in sorted(seeds):
        if u == q:
            prime_lower += 1
            continue
        if any(is_prime(n) for n in range(u+1+(u%2),v,2)):
            separated += 1
            continue
        left, right = adjacent_prime(u,-1), adjacent_prime(v,1)
        gaps[left,right].append((q,u,v))
    check((len(seeds), prime_lower, separated) == (80600, 91, 79661),
          "The seed classification differs from the reference computation.")
    print(f"Seeds {len(seeds)}, lower endpoint prime {prime_lower}, prime-separated {separated}")
    records = []
    for (left,right), pairs in sorted(gaps.items()):
        changes = certify_gap(left,right)
        for q,u,v in sorted(pairs):
            repairs = " ".join(f"{m}->{p}" for m,p in changes)
            records.append((left,right,q,u,v,(v-u)//q,repairs))
    return gaps, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("tables"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--csv", type=Path, help="Write the certified pairs and whole-gap repairs.")
    args = parser.parse_args()
    tables = {name: locate_table(name, args.data_dir, args.fetch) for name in URLS}
    triples = read_triples(tables[ABC])
    odd = read_quadratic_table(tables["oddsort.txt"], 1, 13374)
    even = read_quadratic_table(tables["evensort.txt"], 0, 2849)
    small = set(seeds_from_triples(triples))
    large = set(seeds_from_x(odd, even))
    seeds = small | large
    print(f"Small-prime seeds {len(small)}, large-prime seeds {len(large)}")
    gaps, records = classify(seeds)
    check((len(records),len(gaps)) == (848,847), "Unexpected number of qualifying gaps")
    check(Counter(row[5] for row in records) == {1:828,2:19,3:1},
          "Unexpected distribution of cofactor differences")
    print(f"Certified {len(records)} pairs in {len(gaps)} whole gaps")
    print(f"Height of largest qualifying gap (left endpoint): {max(gaps)[0]}")
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(("left_prime","right_prime","shared_lpf","lower","upper",
                             "cofactor_difference","whole_gap_changes"))
            writer.writerows(records)


if __name__ == "__main__":
    main()
