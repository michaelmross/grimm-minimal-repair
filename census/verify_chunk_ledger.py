"""Audit sweep tiling, imported records, counters, local bounds, and boundary gaps."""

import argparse
import csv
import gzip
from bisect import bisect_left
from collections import defaultdict
from itertools import groupby
from pathlib import Path

from extract_chunk_ledgers import BANDS, FIELDS, MEASURES
from regenerate_range import next_prime, previous_prime, smooth_rows
from verify_census import primes_through, read_table


HERE = Path(__file__).resolve().parent
# Columns in each terminal SUMMARY: chunks, smooth, pairs, runs, groups.
TOTALS = ((932, 2295511139, 24235854, 1375, 1376),
          (8382, 10681894064, 55073023, 593, 593),
          (9736, 58750882308, 176593592, 864, 864),
          (13097, 302632623204, 492557714, 1048, 1048))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ledger(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as file:
        reader = csv.DictReader(file)
        require(reader.fieldnames == FIELDS, f"unexpected header in {path}")
        return [{k: v if k == "timestamp" else int(v) for k, v in row.items()}
                for row in reader]


def witness_counts(record, rows):
    label = f'chunk [{record["left"]}, {record["right"]})'
    lengths = {r.left_prime: r.right_prime - r.left_prime - 1 for r in rows}
    members = defaultdict(set)
    for r in rows:
        members[r.left_prime, r.shared_prime].update((r.first_member, r.second_member))
    maxp = max((r.shared_prime for r in rows), default=0)
    maxn = max(lengths.values(), default=0)
    expected = (len(lengths), len(members), max(map(len, members.values()), default=0),
                maxp, maxn, 0)
    measured = tuple(record[k] for k in ("runs", "groups", "max_class", "max_shared_prime",
                                         "max_run_length", "failures"))
    require(measured == expected, f"{label}: witness statistics disagree")
    where_p = {r.left_prime for r in rows if r.shared_prime == maxp} or {0}
    where_n = {p for p, n in lengths.items() if n == maxn} or {0}
    require(record["left_prime_at_max_shared"] in where_p and
            record["left_prime_at_max_length"] in where_n, f"{label}: extremum location")


def check_seams(cuts, by_prime):
    """Refactor the entire gap straddling each cut, including the upper endpoint."""
    primes = primes_through(904)
    nontrivial = collisions = maximum = 0
    for cut in cuts:
        left = previous_prime(cut)
        if left == cut:
            continue
        right = next_prime(cut)
        width = right - left - 2
        maximum = max(maximum, width)
        require(width <= 904, f"gap at cut {cut} exceeds diameter bound")
        nontrivial += 1
        classes = defaultdict(set)
        for n, q in smooth_rows(left + 1, right, primes[:bisect_left(primes, width + 1)], 905):
            classes[q].add(n)
        actual = {q: members for q, members in classes.items() if len(members) > 1}
        expected = defaultdict(set)
        for row in by_prime.get(left, []):
            require(row.right_prime == right, f"wrong gap at cut {cut}")
            expected[row.shared_prime].update((row.first_member, row.second_member))
        require(actual == expected, f"boundary collision mismatch at {cut}")
        collisions += bool(actual)
    print(f"{len(cuts):,} boundary cuts; {nontrivial:,} straddling gaps regenerated; "
          f"{collisions:,} contained a repeated LPF; largest composite diameter {maximum}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE,
                        help="directory containing the two ledgers and gap_record_diameters.csv")
    parser.add_argument("--catalogue", type=Path, default=HERE / "collisions_below_1e15.csv")
    parser.add_argument("--seams", action="store_true", help="regenerate all boundary gaps")
    args = parser.parse_args()
    records = ledger(args.directory / "sweep_chunks.csv.gz")
    donor = ledger(args.directory / "donor_chunks.csv.gz")
    witnesses = sorted(read_table(args.catalogue), key=lambda r: r.left_prime)
    positions = [r.left_prime for r in witnesses]
    require(positions and positions[0] >= 2 and positions[-1] < 10**15, "catalogue domain")
    with (args.directory / "gap_record_diameters.csv").open(encoding="ascii", newline="") as file:
        bounds = [(int(r["left_prime"]), int(r["composite_diameter"])) for r in csv.DictReader(file)]
    starts = [p for p, _ in bounds]
    require(starts == sorted(set(starts)) and bounds[-1][1] == 904, "gap record table")
    donors = {(r["left"], r["right"]): r for r in donor}
    require(len(donors) == len(donor) == 126, "donor count")
    for k, r in enumerate(donor):
        require(r["band"] == 4 and r["chunk"] == k and not r["imported"] and
                (r["left"], r["right"]) == (10**13 + k * 2**36, 10**13 + (k + 1) * 2**36),
                "donor interval geometry")
    imported = []
    cuts = []
    band_groups = [(b, list(rs)) for b, rs in groupby(records, key=lambda r: r["band"])]
    require([b for b, _ in band_groups] == list(range(4)), "physical band order")
    for b, rows in band_groups:
        low, high = BANDS[b]
        step = (2**30, 2**30, 2**33, 2**36)[b]
        end = low
        for r in rows:
            left, right = r["left"], r["right"]
            require(left == end and left < right <= high, f"coverage at {left}")
            require(r["imported"] in (0, 1) and (not r["imported"] or b == 2), "import flag")
            size = 2**36 if r["imported"] else step
            require(left == low + r["chunk"] * step and right == min(left + size, high),
                    f"chunk geometry at {left}")
            i = bisect_left(starts, right) - 1
            require(i >= 0 and r["diameter"] == bounds[i][1], f"gap-record diameter at {left}")
            if r["imported"]:
                source = donors.get((left, right))
                require(source and all(source[k] == r[k] for k in MEASURES),
                        f"import disagrees with donor at {left}")
                imported.append(source["chunk"])
            witness_counts(r, witnesses[bisect_left(positions, left):bisect_left(positions, right)])
            cuts.append(right)
            end = right
        require(end == high, f"incomplete end of band {b}")
        require(len({r["line"] for r in rows}) == len(rows), f"duplicate source line in band {b}")
        counts = (len(rows),) + tuple(sum(r[k] for r in rows) for k in
                                      ("smooth", "candidate_pairs", "runs", "groups"))
        require(counts == TOTALS[b], f"terminal totals for band {b}: {counts}")
        if b == 2:
            require(sum(r["session"] == 1 for r in rows) == 156, "middle-band resume count")
            # The unused donor prefix provides 20 duplicate measurements at a
            # coarser width. Its first 20 x 8 fine pieces precede every import.
            for i, reference in enumerate(donor[:20]):
                fine = rows[8 * i:8 * (i + 1)]
                require(fine[0]["left"] == reference["left"] and
                        fine[-1]["right"] == reference["right"] and
                        all(r["diameter"] == reference["diameter"] for r in fine),
                        f"unused donor piece {i}: bounds")
                for field in ("smooth", "candidate_pairs", "runs", "groups", "failures"):
                    require(sum(r[field] for r in fine) == reference[field],
                            f"unused donor piece {i}: {field}")
        if b == 3:
            require(max(r["session"] for r in rows) == 8 and
                    sum(r["session"] < 8 for r in rows) == 9585, "final-band resume count")
        print(f"[{low}, {high}): {counts[0]:,} chunks, {counts[1]:,} smooth, "
              f"{counts[2]:,} candidate pairs, {counts[3]:,} gaps, {counts[4]:,} groups.")
    require(imported == list(range(20, 126)), "which donor pieces were imported")
    print(f"Reconciled {len(records):,} completion records; {len(imported)} imports matched.")
    print("The 20 unused donor pieces match the totals of their 160 fine pieces.")
    if args.seams:
        by_prime = defaultdict(list)
        for r in witnesses:
            by_prime[r.left_prime].append(r)
        check_seams(cuts, by_prime)


if __name__ == "__main__":
    main()
