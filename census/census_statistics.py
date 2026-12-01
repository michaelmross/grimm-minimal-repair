"""Recompute the published one-pair statistics from the collision catalogue.

Run beside collisions_below_1e15.csv, or pass the path to that CSV.
All computations use integer arithmetic and the Python standard library.
"""

import argparse
import csv
from collections import Counter
from itertools import groupby
from math import isqrt
from pathlib import Path
from statistics import median


def primes_up_to(bound):
    sieve = bytearray([1]) * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((bound - p * p) // p + 1)
    return [p for p in range(2, bound + 1) if sieve[p]]


def available_primes(left, right, q, u, v, primes):
    """Prime divisors of u or v outside the whole gap's LPF set."""
    first = left + 1
    remaining = list(range(first, right))
    largest = [1] * len(remaining)
    pair_primes = set()
    for p in primes:
        if p > q:
            break
        if u % p == 0 or v % p == 0:
            pair_primes.add(p)
        for i in range(-first % p, len(remaining), p):
            largest[i] = p
            while remaining[i] % p == 0:
                remaining[i] //= p
    # Both pair members are q-smooth. A label above q cannot block them.
    for n in (u, v):
        if remaining[n - first] != 1 or largest[n - first] != q:
            raise ValueError(f"incorrect declared largest factor of {n}")
    used = {p for p, r in zip(largest, remaining) if r == 1}
    return sorted(pair_primes - used)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path,
                        default=Path(__file__).with_name("collisions_below_1e15.csv"))
    args = parser.parse_args()
    fields = ("left_prime", "right_prime", "shared_prime", "first_member", "second_member")
    with args.table.open(encoding="utf-8-sig", newline="") as stream:
        rows = sorted(tuple(int(r[f]) for f in fields) for r in csv.DictReader(stream))
    primes = primes_up_to(max(q for _, _, q, _, _ in rows))
    slack = []
    smallest = []
    exceptional = []
    for (left, right), group in groupby(rows, key=lambda row: row[:2]):
        pairs = list(group)
        if len(pairs) == 1:
            _, _, q, u, v = pairs[0]
            choices = available_primes(left, right, q, u, v, primes)
            slack.append(len(choices))
            if len(choices) <= 1:
                smallest.append((left, right, choices))
        for _, _, q, u, v in pairs:
            if u % (v - u):
                exceptional.append((left, right, q, u, v))

    distribution = Counter(slack)
    differences = Counter((v - u) // q for _, _, q, u, v in rows)
    both_odd = [row for row in rows if row[3] % 2 and row[4] % 2]
    low = [row for row in rows if row[0] < 10**10]
    if exceptional != both_odd or any(v - u != 2*q for _, _, q, u, v in exceptional):
        raise ValueError("exceptional pairs differ from the claimed both-odd shape")
    print(f"One-pair gaps: {len(slack)}")
    print("Available-prime count and frequency:", sorted(distribution.items()))
    print(f"Median: {median(slack)}. At most three: {sum(n for k, n in distribution.items() if k <= 3)}")
    print("Gaps with at most one available prime (left, right, choices):", smallest)
    print(f"Pairs with (v-u) dividing u: {len(rows) - len(exceptional)} of {len(rows)}")
    print("Cofactor difference and frequency:", sorted(differences.items()))
    print(f"Both-odd exceptions with v-u=2q: {len(exceptional)}")
    print(f"Below 10^10: {len(low)} pairs in {len({r[0] for r in low})} gaps")


if __name__ == "__main__":
    main()
