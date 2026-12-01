"""Compare a census CSV with direct factorization of every integer in [low, high).

Bounds refer to left prime endpoints. The calculation closes the last gap
at the first prime at or above high. Requires NumPy and Numba.
"""

import argparse
import csv
from math import isqrt
from pathlib import Path

import numpy as np
from numba import njit


def primes_through(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for prime in range(2, isqrt(limit) + 1):
        if sieve[prime]:
            sieve[prime * prime::prime] = bytes((limit - prime * prime) // prime + 1)
    return np.array([n for n, value in enumerate(sieve) if value], dtype=np.int64)


def first_prime_at_least(n):
    if n <= 2:
        return 2
    candidate = n | 1
    while any(candidate % d == 0 for d in range(3, isqrt(candidate) + 1, 2)):
        candidate += 2
    return candidate


@njit
def largest_factors(start, stop, primes):
    """Return the exact largest prime factor of every integer in [start,stop)."""
    last = stop - 1
    residual = np.arange(start, stop, dtype=np.int64)
    labels = np.ones(stop - start, dtype=np.int64)
    for prime in primes:
        if prime * prime > last:
            break
        for i in range((-start) % prime, len(labels), prime):
            residual[i] //= prime
            labels[i] = prime
        # Every multiple of p**j needs one further division, for j >= 2.
        power = prime * prime
        while power <= last:
            for i in range((-start) % power, len(labels), power):
                residual[i] //= prime
            if power > last // prime:
                break
            power *= prime
    for i in range(len(labels)):
        # Every surviving cofactor is a single prime above sqrt(last).
        if residual[i] > 1:
            labels[i] = residual[i]
    return labels


@njit
def inspect_complete_gaps(start, labels):
    """Scan from left to right, returning the final open gap boundary."""
    previous = -1
    pairs = []
    gap_count = max_gap = 0
    for right in range(len(labels)):
        if labels[right] != start + right:
            continue  # a composite integer
        if previous >= 0:
            gap_count += 1
            max_gap = max(max_gap, right - previous)
            for i in range(previous + 1, right):
                q = labels[i]
                # Two rows labelled q must be multiples of q.
                for j in range(i + q, right, q):
                    if labels[j] == q:
                        pairs.append((start + previous, start + right, q,
                                      start + i, start + j))
        previous = right
    return previous, pairs, gap_count, max_gap


def scan(low, high, block_size):
    first = first_prime_at_least(low)
    if first >= high:
        return [], 0, 0
    last = first_prime_at_least(high)
    primes = primes_through(isqrt(last))
    tail = np.empty(0, dtype=np.int64)
    records = []
    gaps = maximum = 0
    for start in range(first, last + 1, block_size):
        stop = min(start + block_size, last + 1)
        current = largest_factors(start, stop, primes)
        offset = start - len(tail)
        labels = np.concatenate((tail, current))
        boundary, found, count, max_gap = inspect_complete_gaps(offset, labels)
        if boundary < 0:
            raise ArithmeticError("lost the left prime boundary")
        tail = labels[boundary:].copy()
        records.extend(found)
        gaps += count
        maximum = max(maximum, max_gap)
    if len(tail) != 1 or tail[0] != last:
        raise ArithmeticError("final gap is incomplete")
    return sorted(records), gaps, maximum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("low", type=int)
    parser.add_argument("high", type=int)
    parser.add_argument("--census", type=Path,
                        default=Path(__file__).with_name("collisions_below_1e15.csv"))
    parser.add_argument("--block-size", type=int, default=131072)
    args = parser.parse_args()
    if not 2 <= args.low < args.high <= 10**15 or args.block_size < 1:
        parser.error("require 2 <= low < high <= 10**15 and block-size > 0")
    fields = ("left_prime", "right_prime", "shared_prime", "first_member", "second_member")
    with args.census.open(encoding="utf-8-sig", newline="") as f:
        expected = sorted(tuple(int(row[k]) for k in fields) for row in csv.DictReader(f)
                          if args.low <= int(row["left_prime"]) < args.high)
    actual, gaps, max_gap = scan(args.low, args.high, args.block_size)
    if actual != expected:
        absent = sorted(set(expected) - set(actual))[:5]
        excess = sorted(set(actual) - set(expected))[:5]
        raise ValueError(f"census mismatches: missing {absent}, additional {excess}; "
                         f"counts {len(actual)} direct and {len(expected)} recorded")
    collision_gaps = len({row[0] for row in actual})
    print(f"Left-prime range [{args.low}, {args.high}): {gaps} prime gaps, "
          f"max endpoint difference {max_gap}.")
    print(f"Exact catalogue match: {len(actual)} collision pairs in {collision_gaps} gaps.")


if __name__ == "__main__":
    main()
