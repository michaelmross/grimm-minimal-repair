"""Extract reproducible CSV ledgers from the five historical gpf_collisions logs."""

import argparse
import csv
import gzip
import io
import re
from pathlib import Path


BANDS = ((2, 10**12), (10**12, 10**13), (10**13, 10**14), (10**14, 10**15))
DONOR_LIMITS = (10**13, 10**15)
ALL_LIMITS = BANDS + (DONOR_LIMITS,)
FILES = [f"gpf_collisions_{low}_{high}.log" for low, high in ALL_LIMITS]
MEASURES = [
    "left", "right", "diameter", "smooth", "candidate_pairs", "runs", "groups",
    "max_class", "max_shared_prime", "left_prime_at_max_shared", "max_run_length",
    "left_prime_at_max_length", "failures",
]
FIELDS = ["band", "line", "timestamp", "session", "chunk"] + MEASURES + ["imported"]
PATTERN = re.compile(
    r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) DONE k=(\d+) L=(\d+) R=(\d+) "
    r"D=(\d+) smooth=(\d+) pairs=(\d+) runs=(\d+) groups=(\d+) maxgroup=(\d+) "
    r"maxP=(\d+)@(\d+) maxn=(\d+)@(\d+) fails=(\d+) secs=[.\d]+\s*\|\s*(.*)$"
)


def read_original(path, band):
    session = 0
    with path.open(encoding="utf-8-sig") as log:
        for line, text in enumerate(log, 1):
            if " STARTED " in text or " RESUMED " in text:
                session += 1
            if " DONE " not in text:
                continue
            match = PATTERN.fullmatch(text.rstrip())
            if not match or not session:
                raise ValueError(f"{path}:{line}: unrecognized completion line")
            timestamp, chunk, *rest = match.groups()
            note = rest.pop()
            imported = note.startswith("imported from ")
            if imported and (band != 2 or note != "imported from " + FILES[4]):
                raise ValueError(f"{path}:{line}: unknown import source")
            yield dict(band=band, line=line, timestamp=timestamp, session=session,
                       chunk=chunk, **dict(zip(MEASURES, rest)), imported=int(imported))


def write_ledger(rows, path):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped:
            with io.TextIOWrapper(zipped, encoding="ascii", newline="") as output:
                writer = csv.DictWriter(output, FIELDS, lineterminator="\n")
                writer.writeheader()
                writer.writerows(sorted(rows, key=lambda r: (int(r["band"]), int(r["left"]))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log_directory", type=Path)
    parser.add_argument("--output-directory", type=Path, default=Path("."))
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    rows = [list(read_original(args.log_directory / name, band))
            for band, name in enumerate(FILES)]
    write_ledger((r for band in rows[:4] for r in band),
                 args.output_directory / "sweep_chunks.csv.gz")
    write_ledger(rows[4], args.output_directory / "donor_chunks.csv.gz")


if __name__ == "__main__":
    main()
