# Minimal Repair of Largest Prime Factors in Grimm’s Conjecture

This repository contains the reproducibility files for *Minimal Repair of Largest Prime Factors in Grimm's Conjecture* (Michael M. Ross, 2026).

Grimm’s conjecture asks whether each member of a block of consecutive composites can be assigned a distinct prime divisor. Start by assigning each integer its largest prime factor. If a block has $k$ integers but only $s$ distinct largest factors, at least $k-s$ assignments must change. **Minimal repair** means that exactly $k-s$ changes suffice.

**[Read the paper (PDF)](paper/grimm_minimal_repair.pdf)** · [LaTeX source](paper/grimm_minimal_repair.tex)

## Results

| Result | Classification | Data |
| --- | --- | --- |
| Every block of at most 101 consecutive composites admits minimal repair, at every height. | Exactly 847 prime gaps contain a repeated largest-factor pair at separation at most 100. They contain 848 such pairs, and 18 of the gaps begin above $10^{15}$. | [Short-pair catalogue](shortblock/short_pairs.csv) |
| Every prime gap with left endpoint below $10^{15}$ admits minimal repair. | Exactly 3,880 gaps have repeated largest factors. One change suffices in 3,879. The gap $(265621,265703)$ needs two. | [Census with assignments](census/collisions_below_1e15.csv) |

In the two-change gap, 265650 and 265696 both have largest prime factor 23, while 265639 and 265680 both have largest prime factor 41. Assign 11 to 265650 and 5 to 265680. Every other composite in the gap keeps its largest prime factor.

## Check the results

Run these commands from the repository root with Python 3.9 or later. Both Python verifiers use the standard library.

### Replay the finite census

~~~sh
python census/verify_census.py --short-pairs shortblock/short_pairs.csv
~~~

This works offline. It checks both bounding primes, all 781,618 interior integers in the listed gaps, every repeated class, and every replacement. It also compares the two catalogues on the range they share. Expect **3,880 verified gaps** and **830 matching short pairs** in 829 of those gaps.

The exhaustive coverage below $10^{15}$ comes from four completed sweeps. The repository includes their terminal summaries and a Python reference sieve for regenerating selected ranges. A small example checks all gaps whose left prime lies in $[2,100000)$.

~~~sh
python census/regenerate_range.py 2 100000 --output sample.csv
python census/verify_census.py sample.csv
~~~

Expect **36 collision gaps**. [Sweep records](census/sweep_records.md) · [Census and sieve details](census/README.md)

### Regenerate the all-height classification

~~~sh
python shortblock/verify_short_blocks.py --fetch --data-dir shortblock/tables --csv shortblock/regenerated.csv
~~~

On first use this downloads the published tables of von Känel–Matschke and Luca–Najman. The verifier checks their digests, reconstructs **80,600 candidate pairs**, and finds **848 pairs in 847 gaps**. Later runs can omit `--fetch` and use the saved tables offline. The complete tables supply the all-height argument. [Source tables and enumeration](shortblock/README.md)

### Power-of-two check

The `powers/` directory gives an optional PARI/GP replay of the separate power-of-two restriction for a gap with one repeated pair and an even member. Its README records which parts were checked during manuscript preparation. [Power-of-two computation](powers/README.md)

## License

Code: MIT. Note and data: CC-BY 4.0.
