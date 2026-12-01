"""Compare the direct-sieve collision list with the census rows below a bound.

Usage: python3 compare_sieve_census.py sieve_collisions_below_1e10.txt \
           census/collisions_below_1e15.csv 10000000000
The sieve file has lines "left right q u v" from lpfsieve.
"""
import csv
import sys

sieve_path, census_path, bound = sys.argv[1], sys.argv[2], int(sys.argv[3])
census = set()
with open(census_path, newline="") as f:
    for r in csv.DictReader(f):
        if int(r["left_prime"]) < bound:
            census.add(tuple(int(r[k]) for k in ("left_prime", "right_prime", "shared_prime",
                                                 "first_member", "second_member")))
with open(sieve_path) as f:
    sieve = {tuple(map(int, line.split())) for line in f if line.strip()}
print(f"census below {bound:,}: {len(census)} pairs in {len({c[:2] for c in census})} gaps")
print(f"direct sieve below {bound:,}: {len(sieve)} pairs in {len({c[:2] for c in sieve})} gaps")
print("identical:", census == sieve, "| only in census:", sorted(census - sieve),
      "| only in sieve:", sorted(sieve - census))
