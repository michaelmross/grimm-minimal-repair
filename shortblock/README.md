# The separation-100 computation

`verify_short_blocks.py` rebuilds the list of all composite pairs in one prime gap that have equal largest prime factor and separation at most 100. It verifies an optimal assignment of prime divisors throughout each containing gap. Each pair has its own line in `short_pairs.csv`, so the gap with two pairs appears twice. The last field lists every changed assignment. Every other integer between the prime endpoints keeps its largest prime factor.

Use Python 3.9 or later. From the directory containing the script, run

```sh
python verify_short_blocks.py --fetch --csv regenerated.csv
```

The 31-smooth table is included in `sources/`. The first run downloads the two Luca–Najman tables into `tables/`. Later runs can omit `--fetch`. To run offline on another machine, copy `oddsort.txt` and `evensort.txt` into one directory and pass `--data-dir DIRECTORY`. A copy of the 31-smooth table in that directory also takes precedence over the archived copy. The output uses decimal integers, comma-separated fields and LF line endings.

## Complete source data

- Rafael von Känel and Benjamin Matschke, primitive solutions to the S-unit equation over the first eleven primes, 44,641 triples. The data authors distribute this table under CC BY-NC 3.0. [Data catalogue](https://bmatschke.github.io/solving-classical-diophantine-equations/) · [Source table](https://bmatschke.github.io/solving-classical-diophantine-equations/s-unit-equation/solutions_2_3_5_7_11_13_17_19_23_29_31.txt)
- Florian Luca and Filip Najman, corrected list of positive integers $x\ge2$ with $x^2-1$ supported on primes at most 97. The odd and even files contain 13,374 and 2,849 entries. [Corrected paper](https://web.math.pmf.unizg.hr/~fnajman/FLFNMC.pdf) · [Odd table](https://web.math.pmf.unizg.hr/~fnajman/oddsort.txt) · [Even table](https://web.math.pmf.unizg.hr/~fnajman/evensort.txt)

The script checks every source row, the number of distinct solutions, and SHA-256 digests of the sorted numerical data. The authors' published completeness results justify the exhaustive enumeration. The source notes record the licence of the archived table and the expected digests of all three inputs. [Source notes](sources/README.md)

## Verification

Write the pair as $qu,q(u+h)$, where $qh\le100$ and both cofactors are $q$-smooth. The case $q=2$ is impossible by Bertrand's postulate. For $3\le q\le31$, put $g=\gcd(u,h)$. The triple $(u/g,h/g,(u+h)/g)$, with the summands in increasing order, lies in the primitive 31-smooth table. Indeed $h\le33$, so every prime divisor of $h$ is at most 31. Both summand orders and all scales satisfying the separation bound are tested. For $37\le q\le97$, one has $h\in\{1,2\}$. At distance one, take $x=2u+1$ and use the odd table. At distance two, take $x=u+1$ and use both parity tables.

The program tests compositeness and primality using the first twelve prime bases of strong Miller–Rabin with the strict Sorenson–Webster bound enforced on every call. It reconstructs the enclosing prime endpoints for every surviving pair. For a gap of composite diameter $D$, trial division by all primes up to $D$ recovers every factor of each $D$-smooth member. All others can keep their private largest prime. On the smooth members, it checks that the available prime divisors allow distinct assignments with one preferred representative per largest-prime class.

| Quantity | Count |
| --- | ---: |
| Candidate pairs for $q\le31$ | 7,929 |
| Candidate pairs for $q\ge37$ | 72,671 |
| Candidates with prime lower member | 91 |
| Composite candidates separated by a prime | 79,661 |
| Pairs lying inside a single prime gap | 848 |
| Distinct containing prime gaps | 847 |
| Containing gaps beginning above $10^{15}$ | 18 |

The cofactor differences 1, 2 and 3 occur 828, 19 and 1 times. The only containing gap with two repeated largest-prime classes is $(265621,265703)$. The complete results include 846 one-change gaps and this two-change gap.
