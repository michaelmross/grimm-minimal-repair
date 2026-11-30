"""Replay optimal largest-prime-factor assignments in a collision-gap table.

Usage: python verify_census.py [table.csv] [--short-pairs short_pairs.csv]
The default table covers the recorded collision gaps with left prime below
10**15. This verifies listed witnesses. Coverage of unlisted gaps
is a separate property of the sweep that produced the table.
"""

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import groupby
from math import isqrt
from pathlib import Path


BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
DEFAULT_TABLE = Path(__file__).with_name("collisions_below_1e15.csv")


def is_prime(n):
    """Deterministic below 2**64 (Sorenson and Webster, Math. Comp. 2017)."""
    if n < 2:
        return False
    if n >= 2**64:
        raise ValueError("outside the primality range")
    for p in BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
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


def primes_through(n):
    sieve = bytearray([1]) * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((n - p * p) // p + 1)
    return [p for p in range(2, n + 1) if sieve[p]]


@dataclass(frozen=True)
class Row:
    left_prime: int
    right_prime: int
    shared_prime: int
    first_member: int
    second_member: int
    changed_member: int
    replacement_prime: int


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != list(Row.__annotations__):
            raise ValueError("unexpected CSV header")
        return [Row(**{k: int(v) for k, v in record.items()}) for record in reader]


def check_gap(rows):
    left, right = rows[0].left_prime, rows[0].right_prime
    if not (2 <= left < right < 2**64 and is_prime(left) and is_prime(right)):
        raise ValueError("invalid prime endpoints")
    first = left + 1
    size = right - first
    if size < 2:
        raise ValueError("too few interior integers for a collision")
    diameter = size - 1
    remaining = list(range(first, right))
    largest_small = [1] * size
    for p in primes_through(diameter):
        for i in range(-first % p, size, p):
            largest_small[i] = p
            while remaining[i] % p == 0:
                remaining[i] //= p

    # A remaining factor > 1 has some prime divisor > diameter. Consequently
    # its row's LPF occurs exactly once in the interval, irrespective of the
    # factorization of the remaining cofactor.
    small_classes = defaultdict(list)
    for i, residual in enumerate(remaining):
        n = first + i
        if largest_small[i] == 1 or n == largest_small[i]:
            if is_prime(n):
                raise ValueError(f"interior prime {n}")
        if residual == 1:
            small_classes[largest_small[i]].append(n)

    observed = {q: members for q, members in small_classes.items() if len(members) > 1}
    declared = defaultdict(set)
    changed = defaultdict(set)
    replacements = set()
    for row in rows:
        q, p = row.shared_prime, row.replacement_prime
        if not row.first_member < row.second_member:
            raise ValueError("misordered collision pair")
        pair = (row.first_member, row.second_member)
        if row.changed_member in changed[q]:
            raise ValueError(f"repeated change in class {q}")
        declared[q].update(pair)
        changed[q].add(row.changed_member)
        if p > diameter or not is_prime(p) or p in replacements or p in small_classes:
            raise ValueError(f"invalid or reserved replacement {p}")
        if row.changed_member not in pair or row.changed_member % p:
            raise ValueError(f"replacement {p} does not label a colliding member")
        replacements.add(p)
    if {q: set(members) for q, members in observed.items()} != declared:
        raise ValueError(f"collision classes differ: {observed} versus {declared}")
    for q in declared:
        if len(declared[q] - changed[q]) != 1:
            raise ValueError(f"class {q} has the wrong number of retained labels")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path, nargs="?", default=DEFAULT_TABLE)
    parser.add_argument("--short-pairs", type=Path,
                        help="compare the full census with the separation-100 certificate")
    args = parser.parse_args()
    full = args.table.resolve() == DEFAULT_TABLE.resolve()
    if args.short_pairs and not full:
        parser.error("--short-pairs requires the complete default census")
    rows = read_table(args.table)
    # Sort together all witnesses for a gap, including a gap requiring two repairs.
    rows.sort(key=lambda r: (r.left_prime, r.right_prime, r.shared_prime))
    h_counts = Counter()
    repair_counts = Counter()
    interiors = 0
    previous_right = 0
    for (left, right), group in groupby(rows, key=lambda r: (r.left_prime, r.right_prime)):
        if left < previous_right:
            raise ValueError(f"overlapping prime gaps at {left}")
        previous_right = right
        group = list(group)
        try:
            check_gap(group)
        except ValueError as error:
            raise ValueError(f"gap ({left}, {right}): {error}") from error
        repair_counts[len(group)] += 1
        interiors += right - left - 1
        for row in group:
            h_counts[(row.second_member - row.first_member) // row.shared_prime] += 1
    if full:
        if not all(2 <= r.left_prime < 10**15 for r in rows):
            raise ValueError("a left endpoint lies outside the declared range")
        if repair_counts != {1: 3879, 2: 1} or h_counts != {1: 3820, 2: 55, 3: 5, 4: 1}:
            raise ValueError("record counts differ from the published totals")
    print(f"Verified {sum(repair_counts.values()):,} listed gaps and {interiors:,} interior integers.")
    print("Gaps by number of repairs:", dict(sorted(repair_counts.items())))
    print("Pairs by cofactor difference:", dict(sorted(h_counts.items())))
    if args.short_pairs:
        scan_pairs = {(r.left_prime, r.right_prime, r.shared_prime, r.first_member, r.second_member)
                      for r in rows if r.second_member - r.first_member <= 100}
        with args.short_pairs.open(encoding="utf-8-sig", newline="") as f:
            columns = ("left_prime", "right_prime", "shared_lpf", "lower", "upper")
            certificate_pairs = [tuple(int(r[k]) for k in columns) for r in csv.DictReader(f)
                                 if int(r["left_prime"]) < 10**15]
        if len(certificate_pairs) != len(scan_pairs) or set(certificate_pairs) != scan_pairs:
            raise ValueError("the finite census and the short-pair certificate disagree")
        print(f"Matched all {len(scan_pairs)} short collision pairs below 10**15.")


if __name__ == "__main__":
    main()
