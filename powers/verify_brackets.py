"""Replay the recorded power-of-two brackets; optionally reconstruct their offsets."""

import argparse
import csv
from math import isqrt
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
FIELDS = ("j", "left_offset", "right_offset", "D_smooth_rows")
MAX_WIDTH = 6458


def small_primes(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p in range(2, limit + 1) if flags[p]]


PRIMES = small_primes(MAX_WIDTH)


def sieve_bracket(j, lower, upper):
    width = lower + upper
    if min(lower, upper) < 1 or width > MAX_WIDTH:
        raise ValueError(f"j={j}: inadmissible offsets {lower}, {upper}")
    first = (1 << j) - lower + 1
    count = width - 1
    diameter = width - 2
    remaining = list(range(first, first + count))
    largest = [0] * count
    for p in PRIMES:
        if p > diameter:
            break
        for i in range(-first % p, count, p):
            while remaining[i] % p == 0:
                remaining[i] //= p
            largest[i] = p
    smooth = [p for p, rest in zip(largest, remaining) if rest == 1]
    if len(smooth) != len(set(smooth)):
        raise ValueError(f"j={j}: repeated largest prime factor among smooth rows")
    return len(smooth)


def reconstruct(output):
    import gmpy2
    with output.open("x", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS)
        for j in range(2, 1346):
            center = gmpy2.mpz(1) << j
            lower = int(center - gmpy2.prev_prime(center))
            upper = int(gmpy2.next_prime(center) - center)
            writer.writerow((j, lower, upper, sieve_bracket(j, lower, upper)))
            if j % 100 == 0:
                f.flush()
                print(f"Reconstructed through exponent {j}", flush=True)


def prove_endpoints(rows, gp):
    # Data have passed exact field, integer, count, exponent and bound checks.
    # GP's interactive error handler may continue after an error. Require a
    # per-bracket success line as well as a successful process exit.
    commands = ["default(parisizemax,536870912);"]
    expected = []
    for j, lower, upper, _ in rows:
        marker = f"PROVED {j}"
        commands.append(
            f'if(isprime(2^{j}-{lower}) && isprime(2^{j}+{upper}),'
            f'print("{marker}"),quit(1));'
        )
        expected.append(marker)
    result = subprocess.run(
        [gp, "-fq"], input="\n".join(commands + ["quit(0);", ""]),
        capture_output=True, text=True, check=True,
    )
    if result.stdout.splitlines() != expected:
        raise RuntimeError("GP did not confirm every exponent. " + result.stderr[-500:])
    print(f"PARI/GP proved {2 * len(rows)} bracket endpoints prime.")


def check_review(rows, directory):
    with (directory / "power_of_two_proofs.tsv").open(encoding="ascii", newline="") as f:
        records = csv.reader((line for line in f if not line.startswith("#")), delimiter="\t")
        header = ("j", "left_offset", "right_offset", "width", "left_proved",
                  "right_proved", "smooth_rows")
        if tuple(next(records)) != header:
            raise ValueError("Unexpected proof table header")
        table = [tuple(map(int, record)) for record in records]
    with (directory / "pari_isprime_raw.log").open(encoding="ascii") as f:
        log = [tuple(map(int, line.split())) for line in f if not line.startswith("#")]
    for record, tab, raw in zip(rows, table, log, strict=True):
        j, lower, upper, smooth = record
        width = lower + upper
        if tab != (j, lower, upper, width, 1, 1, smooth):
            raise ValueError(f"j={j}: proof table disagrees with reconstructed bracket")
        if raw != (j, width, 1, 1):
            raise ValueError(f"j={j}: raw PARI proof log disagrees with reconstructed bracket")
    print(f"Matched all {len(rows)} bracket rows and {2 * len(rows)} recorded PARI isprime successes.")


def verify(path):
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        if tuple(next(reader)) != FIELDS:
            raise ValueError("Unexpected CSV header")
        rows = [tuple(map(int, row)) for row in reader]
    if [row[0] for row in rows] != list(range(2, 1346)):
        raise ValueError("Expected one row per exponent from 2 through 1345")
    width_max = smooth_total = positions = 0
    widest = []
    for j, lower, upper, reported in rows:
        smooth = sieve_bracket(j, lower, upper)
        if reported != smooth:
            raise ValueError(f"j={j}: expected {reported} smooth rows, observed {smooth}")
        width = lower + upper
        smooth_total += smooth
        positions += width - 1
        if width > width_max:
            widest = []
            width_max = width
        if width == width_max:
            widest.append(j)
    if (width_max, widest, smooth_total) != (6458, [1297], 1348):
        raise ValueError(f"Unexpected aggregate {(width_max, widest, smooth_total)}")
    print(f"Verified {len(rows)} bracket interiors, containing {positions} positions.")
    print(f"Largest width {width_max}, attained at j={widest[0]}.")
    print(f"Diameter-smooth rows {smooth_total}. No repeated largest prime factor.")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", nargs="?", type=Path, default=HERE / "power_two_brackets.csv")
    parser.add_argument("--reconstruct", action="store_true",
                        help="create a new manifest using gmpy2's candidate prime search")
    parser.add_argument("--prove-endpoints", action="store_true",
                        help="add rigorous isprime checks using PARI/GP on PATH")
    parser.add_argument("--review-dir", type=Path,
                        help="compare with the reviewer's archived table and raw proof log")
    parser.add_argument("--gp", default="gp", help="path to the PARI/GP executable")
    args = parser.parse_args()
    if args.reconstruct:
        reconstruct(args.manifest)
    records = verify(args.manifest)
    if args.review_dir:
        check_review(records, args.review_dir)
    if args.prove_endpoints:
        prove_endpoints(records, args.gp)
    else:
        print("To rerun endpoint primality proofs, supply --prove-endpoints and PARI/GP.")
