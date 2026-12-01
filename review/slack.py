"""Slack and structure of the repeated pairs in the census.

Usage: python3 slack.py census/collisions_below_1e15.csv

slack = number of distinct primes dividing u or v that are not a largest prime factor
of any member of the gap. A one-pair gap admits minimal repair iff slack >= 1.
Also lists the pairs with both members odd and the pairs where d = v - u does not divide u.
Requires: gmpy2, and indep_verify.py in the same folder.
"""
import csv
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_verify import analyze_gap  # noqa: E402

gaps = defaultdict(list)
with open(sys.argv[1], newline="") as f:
    for rec in csv.DictReader(f):
        lp, rp = int(rec["left_prime"]), int(rec["right_prime"])
        gaps[(lp, rp)].append((int(rec["shared_prime"]), int(rec["first_member"]),
                               int(rec["second_member"])))
slack_hist = Counter()
only_two = 0
tight = []
odd_pairs = []
nondiv = []
for (lp, rp), recs in sorted(gaps.items()):
    classes, facmap, D = analyze_gap(lp, rp)
    L = set(classes)
    for q, a, b in recs:
        avail = sorted(set(p for p in facmap[a] + facmap[b] if p not in L))
        if len(recs) == 1:
            slack_hist[len(avail)] += 1
            if avail == [2]:
                only_two += 1
            if len(avail) == 1:
                tight.append((lp, rp, q, a, b, avail))
        if a % 2 and b % 2:
            odd_pairs.append((lp, rp, q, a, b, (b - a) // q, avail))
        if a % (b - a):
            nondiv.append((lp, q, a, b, (b - a) // q))
n = sum(slack_hist.values())
cum, median = 0, None
for s in sorted(slack_hist):
    cum += slack_hist[s]
    if median is None and 2 * cum >= n:
        median = s
print(f"slack histogram over {n:,} one-pair gaps:", dict(sorted(slack_hist.items())))
print("median slack:", median, "| gaps with slack <= 3:",
      sum(v for s, v in slack_hist.items() if s <= 3))
print("one-pair gaps whose only available replacement is 2:", only_two)
print("slack-1 gaps:", tight)
print("both-odd pairs (left, right, q, u, v, h, available primes):")
for t in odd_pairs:
    print("  ", t)
print("pairs where v - u does not divide u (left, q, u, v, h):")
for t in nondiv:
    print("  ", t)
