# Minimal repair in short blocks: a proof by algorithm through diameter 162

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.1478554084-blue.svg)](https://doi.org/10.5281/zenodo.24808820)

This repository accompanies the note [*Minimal Repair of Largest Prime Factors in Short Blocks: A Proof by Algorithm through Diameter 162*](https://doi.org/10.5281/zenodo.24807959) (Michael M. Ross, 2026). It extends [grimm-minimal-repair](https://github.com/michaelmross/grimm-minimal-repair), whose short-block theorem covers blocks of at most 101 composites.

## Result

**Theorem.** Every block of at most 163 consecutive composite integers admits minimal repair, at every height. Consequently every prime gap of width at most 164 admits minimal repair and satisfies Grimm's conjecture.

Minimal repair means that if a block has *k* members and *s* distinct largest prime factors, exactly *k − s* members must change from their largest prime factor to obtain distinct prime divisors.

The proof combines the earlier results (separations up to 100, the census below 10^15, the power-of-two brackets) with five algorithms:

| Algorithm | Program | Certifies |
| --- | --- | --- |
| A | `code/pell_sweep.c` | the complete list of consecutive 151-smooth pairs (86,125) by Lehmer's method |
| B | `code/height_bound.py` | height bounds by lattice reduction: consecutive 151-smooth pairs below 2^540 and 199-smooth below 2^690; odd 151-smooth *u*, *u*+2 with *u*+2 ≤ 2^540, which makes the even-*X* lists complete |
| C | `code/composite_check.py` | every repeated pair at a composite separation 101–162: 51,405 candidates, 22 inside one gap |
| D | `code/pair_check.py` | no two prime-separation classes share a block: 21,377 patterns, all excluded |
| E | `code/gap_repair.py` | minimal repair of the three same-gap cases above 10^15, at separations 118, 134 and 158 |

`code/independent_check.py` is a second implementation of Algorithms C, D and E, written from the algorithm statements in the note. The two implementations give identical counts at diameters 148 and 162.

## Unconditional values of OEIS A002071

| n | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| prime(n) | 89 | 97 | 101 | 103 | 107 | 109 | 113 | 127 | 131 | 137 | 139 | 149 | 151 |
| a(n) | 11134 | 13374 | 16167 | 19507 | 23367 | 27949 | 33233 | 39283 | 46166 | 54150 | 63428 | 74007 | 86125 |

These agree with the values in OEIS that assume an effective abc conjecture (L. A. Brown for n ≤ 33, S. A. Troisi for n = 34–36). The largest elements, A002072(24)–A002072(36), agree with the b-file of Ken Clements, computed by a search whose cap is not derived from a proved height bound. Draft submissions for A002071 and A002072 are in [`oeis/`](oeis/A002071_draft.txt).

## Contents

| Path | Contents |
| --- | --- |
| `code/` | all programs, `run_sweep.sh` (restartable parts), `fetch_tables.sh`, `verify_all.sh` |
| `data/` | complete lists of lower members *b* with *b(b+1)* Q-smooth for Q = 109, 137 and 151, and the even *X* with *X²−1* Q-smooth; `SHA256SUMS` |
| `results/` | outputs of Algorithms B–E and of the second implementation, the sweep logs and part summaries, and a second-machine replication of part 15 of the 137-smooth run |
| `results/diameter148/` | both implementations at diameter 148, on the 137-smooth list |

Each list contains the lists for smaller Q as subsets: L(101) is the 101-smooth part of `data/smooth109_pairs.txt`.

## Check the proof

From the repository root, with Python 3.9+, `gmpy2` and `sympy` (and `fpylll`, `mpmath` for steps 6 and 7):

```sh
code/fetch_tables.sh
git clone https://github.com/michaelmross/grimm-minimal-repair ../grimm-minimal-repair
code/verify_all.sh ../grimm-minimal-repair
```

This checks the digests of the lists, reruns Algorithms C, D and E with both implementations, compares each output byte for byte with `results/`, and reruns three height certificates (two for consecutive pairs, one at distance two). Any mismatch stops the script with a non-zero exit status. It takes about a minute after the download.

## Recompute the lists

Algorithm A needs a C compiler and GMP (on Ubuntu or WSL2: `sudo apt install build-essential libgmp-dev`).

```sh
gcc -O3 -march=native -o code/pell_sweep code/pell_sweep.c -lgmp -lpthread -lm
code/run_sweep.sh 151 542 $(nproc) 64 runs151          # 42 hours on four threads; rerun to resume
python3 code/merge_sweep.py 151 runs151 64 data/smooth109_pairs.txt
```

The merge checks that all 2^36 − 1 kernels were processed, that every record is smooth, that the 109-smooth subset equals `data/smooth109_pairs.txt`, and that the counts match A002071. It writes `smooth151_pairs.txt` and `smooth151_evenX.txt`, which must match the digests in `data/SHA256SUMS`.

Installation check (about a minute): `code/pell_sweep -Q 137 -cap 464 -threads $(nproc) -out test/s137 -part 255/256` must report `kernels=33554432 convergents=8119216096 period_below_cap=94 ambiguous=0 twin_records=4 even_records=0`.

The cap for a sweep at Q is the larger certified exponent from `python3 code/height_bound.py Q 1` (consecutive pairs) and `python3 code/height_bound.py Q 2` (odd pairs at distance two, for the even X), plus 2. The 128-bit loop is valid for Q ≤ 181.

## Sources

- D. H. Lehmer, [On a problem of Størmer](https://doi.org/10.1215/ijm/1256067456), *Illinois J. Math.* 8 (1964).
- F. Luca and F. Najman, On the largest prime factor of x²−1, *Math. Comp.* 80 (2011), with [erratum](https://doi.org/10.1090/S0025-5718-2013-02696-8). The 97-smooth sweep reproduces their corrected tables exactly.
- R. von Känel and B. Matschke, [S-unit equation tables](https://github.com/bmatschke/solving-classical-diophantine-equations) (CC BY-NC 3.0, fetched, not redistributed).
- E. M. Matveev, An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers. II, [*Izv. Math.* 64 (2000)](https://doi.org/10.1070/IM2000v064n06ABEH000314), Corollary 2.3. Starting bound for the distance-two certificates.
- J. Sorenson and J. Webster, Strong pseudoprimes to twelve prime bases, *Math. Comp.* 86 (2017).
- M. M. Ross, [Minimal repair of largest prime factors in Grimm's conjecture](https://doi.org/10.5281/zenodo.24700136) (2026).

## License

Code: MIT. Note, data and results: CC BY 4.0. See [LICENSE.md](LICENSE.md).
