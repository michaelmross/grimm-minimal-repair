"""Find all LPF-collision gaps with left prime in [low, high), high <= 10**15.

This standard-library reference sieve is intended for independent subrange
checks. It uses the published maximal prime-gap length 906 through 10**15.
Run e.g. python regenerate_range.py 2 100000 --output check.csv
"""

import argparse
import csv
import os
import sys
import tempfile
from collections import defaultdict
from dataclasses import astuple
from pathlib import Path

from verify_census import Row, is_prime, primes_through


MAX_LEFT_EXCLUSIVE = 10**15
MAX_DIAMETER = 904  # gap length minus two, not number of composites


def next_prime(n):
    """Smallest prime at least n."""
    if n <= 2:
        return 2
    n |= 1
    while not is_prime(n):
        n += 2
    return n


def previous_prime(n):
    """Largest prime at most n, for n >= 2."""
    if n < 3:
        return 2
    n -= (n + 1) % 2
    while not is_prime(n):
        n -= 2
    return n


def smooth_rows(start, stop, primes, block_size):
    """Yield each composite whose prime divisors are in primes and its LPF."""
    for lo in range(start, stop, block_size):
        hi = min(lo + block_size, stop)
        residual = list(range(lo, hi))
        largest = [0] * len(residual)
        for p in primes:
            for i in range(-lo % p, len(residual), p):
                largest[i] = p
                while residual[i] % p == 0:
                    residual[i] //= p
        for i, cofactor in enumerate(residual):
            n = lo + i
            if cofactor == 1 and largest[i] < n:
                yield n, largest[i]


def collision_gaps(low, high, block_size):
    first = next_prime(low)
    if first >= high:
        return
    stop = next_prime(high)  # completes the final owned gap
    bound = min(MAX_DIAMETER, stop - first - 2)
    if bound < 2:
        return
    last = {}
    covered_until = first
    for n, q in smooth_rows(first + 1, stop, primes_through(bound), block_size):
        other = last.get(q)
        last[q] = n  # retained across sieve blocks
        if other is None or other < covered_until or n - other > bound:
            continue
        right = next_prime(other + 1)
        if right > n:
            left = previous_prime(other - 1)
            yield left, right
            covered_until = right


def repair_gap(left, right):
    """Find a minimum-change assignment or raise on a counterexample."""
    first = left + 1
    d = right - left - 2
    residual = list(range(first, right))
    factors = [[] for _ in residual]
    classes = defaultdict(list)
    for p in primes_through(d):
        for i in range(-first % p, len(residual), p):
            factors[i].append(p)
            while residual[i] % p == 0:
                residual[i] //= p
    for i, remainder in enumerate(residual):
        if remainder == 1:
            classes[factors[i][-1]].append(first + i)

    allowed = {}
    for q, members in classes.items():
        if len(members) < 2:
            continue
        for n in members:
            allowed[n] = [q] + [p for p in factors[n - first] if p not in classes]
    if not allowed:
        raise ArithmeticError(f"no repeated LPF in ({left}, {right})")

    owner = {}

    def augment(n, visited):
        for p in allowed[n]:
            if p in visited:
                continue
            visited.add(p)
            if p not in owner or augment(owner[p], visited):
                owner[p] = n
                return True
        return False

    for n in allowed:
        if not augment(n, set()):
            raise ArithmeticError(f"minimal repair fails in ({left}, {right})")
    label = {n: p for p, n in owner.items()}
    for q, members in sorted(classes.items()):
        if len(members) < 2:
            continue
        # All replacement labels lie outside classes. A missing q can be
        # restored to any one member without affecting another class.
        keeper = owner.get(q, members[0])
        label[keeper] = q
        for n in members:
            if n != keeper:
                a, b = sorted((keeper, n))
                yield Row(left, right, q, a, b, n, label[n])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("low", type=int)
    parser.add_argument("high", type=int)
    parser.add_argument("--block-size", type=int, default=65536)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 2 <= args.low < args.high <= MAX_LEFT_EXCLUSIVE:
        parser.error("require 2 <= low < high <= 10**15")
    if args.block_size < 1:
        parser.error("block size must be positive")
    count = 0
    tmp = tempfile.NamedTemporaryFile(
        dir=args.output.parent, mode="w", encoding="ascii", newline="", delete=False
    )
    try:
        with tmp:
            writer = csv.writer(tmp, lineterminator="\n")
            writer.writerow(Row.__annotations__)
            for left, right in collision_gaps(args.low, args.high, args.block_size):
                writer.writerows(astuple(record) for record in repair_gap(left, right))
                count += 1
        os.replace(tmp.name, args.output)
    finally:
        Path(tmp.name).unlink(missing_ok=True)
    print(f"Completed left-prime range [{args.low}, {args.high}): {count:,} collision gaps.",
          file=sys.stderr)


if __name__ == "__main__":
    main()
