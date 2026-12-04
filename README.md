# Minimal Repair of Largest Prime Factors in Grimm’s Conjecture

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.1478554084-blue.svg)](https://doi.org/10.5281/zenodo.24808820)

This repository contains the reproducibility files for [*Minimal Repair of Largest Prime Factors in Grimm's Conjecture*](http://doi.org/10.5281/zenodo.24700137) (Michael M. Ross, 2026).

Grimm’s conjecture asks whether each member of a block of consecutive composites can be assigned a distinct prime divisor. Start by assigning each integer its largest prime factor. If a block has $k$ integers but only $s$ distinct largest factors, at least $k-s$ assignments must change. **Minimal repair** means that exactly $k-s$ changes suffice.

## Results

| Result | Classification | Data |
| --- | --- | --- |
| Every block of at most 101 consecutive composites admits minimal repair, at every height. | Exactly 847 prime gaps contain a repeated largest-factor pair at separation at most 100. They contain 848 such pairs, and 18 of the gaps begin above $10^{15}$. | [Short-pair catalog](shortblock/short_pairs.csv) |
| Every prime gap with left endpoint below $10^{15}$ admits minimal repair. | Exactly 3,880 gaps have repeated largest factors. One change suffices in 3,879. The gap $(265621,265703)$ needs two. | [Census with assignments](census/collisions_below_1e15.csv) |

In the two-change gap, 265650 and 265696 both have largest prime factor 23, while 265639 and 265680 both have largest prime factor 41. Assign 11 to 265650 and 5 to 265680. Every other composite in the gap keeps its largest prime factor.

The short-block result implies ordinary Grimm for every prime gap whose endpoint difference is at most 102, at every height. In the finite census, a one-pair gap has a median of 12 available replacement primes. The gap $(23,29)$ is the only such gap with exactly one available replacement, namely 2.

## Check the results

Run these commands from the repository root with Python 3.9 or later. Both Python verifiers use the standard library.

### Replay the finite census

~~~sh
python census/verify_census.py --short-pairs shortblock/short_pairs.csv
~~~

This works offline. It checks both bounding primes, all 781,618 interior integers in the listed gaps, every repeated class, and every replacement. It also compares the two catalogues on the range they share. Expect **3,880 verified gaps** and **830 matching short pairs** in 829 of those gaps.

The four completed sweeps below $10^{15}$ contain 32,147 chunks. The chunk ledger records the endpoints, smooth counts, candidate pairs and collision totals. Its verifier reconciles all 106 imported chunks with the donor log. With `--seams` it independently checks the gap containing every chunk cut. The original logs identify the executable as `gpf_collisions` and give no source revision. [Chunk records and audit](census/SWEEP_AUDIT.md)

The reference sieve regenerates selected ranges. This example checks every gap whose left prime lies in $[2,100000)$.

~~~sh
python census/regenerate_range.py 2 100000 --output sample.csv
python census/verify_census.py sample.csv
~~~

Expect **36 collision gaps**. [Sweep records](census/sweep_records.md) · [Census and sieve details](census/README.md)

### Regenerate the all-height classification

~~~sh
python shortblock/verify_short_blocks.py --fetch --data-dir shortblock/tables --csv shortblock/regenerated.csv
~~~

The von Känel–Matschke table is included. On first use the verifier downloads the two Luca–Najman tables from the University of Zagreb. It checks the three numerical digests, reconstructs **80,600 candidate pairs**, and finds **848 pairs in 847 gaps**. Later runs can omit `--fetch` and use the saved tables offline. [Source tables and enumeration](shortblock/README.md)

### Check the direct sieve and the replacement counts

The direct sieve computes the largest prime factor of every integer in a selected range and compares all collisions with the census. The statistics script counts the available replacement primes for each one-pair gap. [Direct sieve and recorded comparisons](census/DIRECT_SIEVE.md) · [Replacement-prime statistics](census/CENSUS_STATISTICS.md)

The independent review of repository commit `71bf939` also includes a C sieve and its complete output below $10^{10}$. All 617 recorded pairs in 616 gaps match the census, including both bounding primes and both composite members. A fresh direct sieve of all 455,052,511 prime gaps below that bound also reproduced the same list. The accompanying verification programs and original run output are in [review/](review/README.md).

### Power-of-two check

If minimal repair fails in a one-pair gap with an even member of the repeated pair, its left prime exceeds $10^{405}$. All 1,344 independently reconstructed brackets agree with the reviewer's endpoint offsets, PARI primality results and interior smooth counts. [Power-of-two computation](powers/README.md) · [PARI run log](review/pari_isprime_raw.log) · [Proof table](review/power_of_two_proofs.tsv)

## License

Code: MIT. Note and data: CC-BY 4.0.
