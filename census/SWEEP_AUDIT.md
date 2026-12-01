# Auditing the collision sweep through 10^15

Run these commands in the census directory with Python 3.9 or later.

```sh
python verify_chunk_ledger.py --seams
python verify_census.py
```

The first program checks the completion records against the catalogue and separately searches every prime gap that straddles a chunk boundary. The second factors the relevant rows of each listed gap and checks its repair. Both use only the Python standard library.

## Coverage and provenance

Each row of `sweep_chunks.csv.gz` transcribes one original `DONE` line. Each interval is half-open. Source line numbers and session numbers start at 1. The rows are sorted by interval because parallel workers wrote their completions out of order. The band identifiers and original filenames correspond as follows.

| Band | Original log | Chunks | Smooth integers | Candidate pairs | Gaps | Repeated classes |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | `gpf_collisions_2_1000000000000.log` | 932 | 2,295,511,139 | 24,235,854 | 1,375 | 1,376 |
| 1 | `gpf_collisions_1000000000000_10000000000000.log` | 8,382 | 10,681,894,064 | 55,073,023 | 593 | 593 |
| 2 | `gpf_collisions_10000000000000_100000000000000.log` | 9,736 | 58,750,882,308 | 176,593,592 | 864 | 864 |
| 3 | `gpf_collisions_100000000000000_1000000000000000.log` | 13,097 | 302,632,623,204 | 492,557,714 | 1,048 | 1,048 |
| Total | | 32,147 | 374,360,910,715 | 748,460,183 | 3,880 | 3,881 |

The program verifies that the four bands tile [2, 10^15), that each chunk has its logged width (with truncation at the band end), and that each band reproduces the per-band totals transcribed in the verifier from the records in `terminal_summaries.txt`. Within every chunk it groups catalogue witnesses by the left prime of the gap. The resulting gap and class counts, largest class size, largest shared prime, longest collision run and locations of the two extrema agree with the ledger. All failure counters are zero. The smooth counts and candidate counts are historical measurements; a complete fresh enumeration of those counters would require repeating the sweep.

In band 2 the restart on 2026-10-15 at 10:39:34 records 156 completions from the earlier session and 106 imports from the partial log `gpf_collisions_10000000000000_1000000000000000.log`. The primary grid uses a nominal width of 2^33, and each imported piece spans eight such widths. The identifier `chunk` records its starting grid index. Each import has its own completion line in the primary log. Those lines match donor chunks 20 through 125 inclusive on both physical endpoints, the smoothness bound, every count and both extrema with their locations. These imports contain 165 collision gaps. Donor pieces 0 through 19 provide a coarser duplicate measurement of 160 primary pieces; their smooth, candidate-pair, gap, class and failure counts agree on each of the 20 intervals. The 126 donor completions are supplied separately in `donor_chunks.csv.gz`. Only the four primary bands enter the total.

The final primary band was completed in eight sessions. At the start of the final session, 9,585 pieces had already completed. Their individual `DONE` lines remain in the log. Across the eight sessions every final-band piece occurs exactly once. All five logs identify the executable as `gpf_collisions`. The original build identifier, compiler flags and source revision are unknown.

## Diameter and boundary checks

For consecutive primes p and q a collision has largest prime factor at most q − p − 2, the diameter of the composite interior. A chunk [L, R) owning gaps by their left prime therefore admits the upper bound given by the largest record diameter attained at a prime below R. The verifier selects this record independently for every chunk. All 32,147 values agree with the logged D. The table starts at the last record before the *smallest chunk right endpoint*, 1,073,741,826. It covers all changes through 10^15. Its final record occurs at 218,209,405,436,543 and gives D = 904. The source table gives numbers of intervening composites; subtract one to obtain the diameter. The following record begins above 10^15. [C. Caldwell et al., Table of Known Maximal Gaps](https://t5k.org/notes/GapsTable.html)

With `--seams`, the verifier finds the consecutive primes enclosing each nonprime cut, including the upper cutoff 10^15. It divides every interior integer by all primes through the actual local diameter. An integer with a remaining cofactor greater than one has a prime divisor exceeding that diameter, so its largest prime divisor cannot repeat in the gap. Grouping all exhausted rows by their largest prime divisor therefore gives every collision there. All 32,146 interior cuts and the upper cutoff were composite. None of their 32,147 enclosing prime gaps contained a repeated largest prime divisor. The greatest composite diameter among them was 360. This check addresses collisions that could otherwise be lost at a boundary. In the interiors of chunks the assertion of completeness still relies on the historical sweep.

## Rebuild the ledgers from the original logs

```sh
python extract_chunk_ledgers.py /path/to/original/logs --output-directory rebuilt
```

The extractor needs the four primary files named above and the partial donor log. It preserves the recorded completion timestamp, log line, session, chunk identifier, physical endpoints, bound D, counters, maxima, extremum locations, failure count and import flag. The one-based session counter starts at each `STARTED` or `RESUMED` marker. On imported entries the timestamp is the receipt time; the donor ledger contains the original completion time for the same interval. The ledger omits wall-clock runtime and progress estimates. The header fields `max_run_length` and `left_prime_at_max_length` refer to the number of composites in a collision gap and its left endpoint.
