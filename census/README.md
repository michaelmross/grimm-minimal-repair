# Collision-gap witnesses and independent range sieve

Use Python 3.9 or later. Both programs use only the standard library.

## Replay the complete witness table

```text
python verify_census.py
```

`collisions_below_1e15.csv` contains one row per repeated largest-prime-factor class in the three original exports. Their bounds are interpreted as half-open ranges on the left prime.

| Export | Collision gaps | Repeated classes |
| --- | ---: | ---: |
| `gpf_collisions_2_10000000000000.csv` | 1,968 | 1,969 |
| `gpf_collisions_10000000000000_100000000000000.csv` | 864 | 864 |
| `gpf_collisions_100000000000000_1000000000000000.csv` | 1,048 | 1,048 |
| Total | 3,880 | 3,881 |

The two component CSVs below 10¹³ and the combined export contain the same 1,969 collision records, including the member factorizations. They differ in their assignment fields. For all 593 pairs in [10¹², 10¹³), the earlier component export changes both members, which already gives ordinary distinct representatives. The combined export records one change per pair, and the verifier checks that these one-change assignments attain the minimum. The earlier partial [10¹³, 10¹⁵) export contains 206 records that coincide with entries of the completed [10¹³, 10¹⁴) export, including their assignments.

Each row gives the endpoint primes, the repeated largest prime, the two members of that class, and the recorded replacement. All other members keep their largest prime factors. The verifier proves that the endpoints are consecutive primes, recomputes the repeated classes and checks every changed assignment. In total it checks 781,618 interior integers. Exactly 3,879 gaps require one change. In (265621, 265703) the original sweep changed 265650 to 11 and 265680 to 5. Cofactor differences 1, 2, 3 and 4 occur 3,820, 55, 5 and 1 times respectively.

To cross-check the complete finite census against the separately generated table in the short-block supplement, supply the path to its CSV.

```text
python verify_census.py --short-pairs ../shortblock/short_pairs.csv
```

The two computations agree on all 830 collision pairs of separation at most 100 lying in the finite census. These pairs occupy 829 distinct gaps.

For a gap between consecutive primes $a<b$, its composite diameter is $d=b-a-2$. Factoring each interior row by the primes through $d$ gives its exact largest prime factor whenever the row is $d$-smooth. Every remaining row has a unique largest prime greater than $d$. This suffices to verify the full assignment. Endpoint and interior primality tests use the first twelve prime Miller–Rabin bases in the deterministic range below $2^{64}$. See J. Sorenson and J. Webster, *Strong pseudoprimes to twelve prime bases*, Mathematics of Computation **86** (2017), 985–1003. [DOI](https://doi.org/10.1090/mcom/3134)

## Independently regenerate all collisions in a subrange

```text
python regenerate_range.py 2 100000 --output sample.csv
python verify_census.py sample.csv
python regenerate_range.py 265621 265622 --block-size 7 --output double_sample.csv
python regenerate_range.py 100433958111041 100433958111042 --block-size 13 --output high_sample.csv
```

The two limits are bounds on the **left prime**. The lower limit is included and the upper limit is excluded. The sieve closes the last gap at the first prime at or beyond the upper limit. Adjacent ranges therefore partition the gaps, including any gap straddling their common boundary. Sieve blocks carry forward the previous occurrence of every largest-prime label, including when the two members fall in different blocks. The script accepts integers with `2 <= low < high <= 10**15`. It streams results into a temporary file and replaces the requested output upon successful completion.

Nicely's gap table gives $b-a \le 906$ over this range, so a repeated prime factor is at most 904. The reference program divides out all primes through 904 in consecutive blocks, keeping composite rows with residual 1. If an LPF repeats inside a gap, two consecutive occurrences of that LPF in the ordered list of retained rows belong to that gap. Testing candidate pairs for an intervening prime therefore finds every collision gap. The program recomputes the complete set of repeated classes there and solves the restricted matching problem. It reports any failure and accepts any attained optimal assignment, which need not choose the same replacement as the original scan. See T. R. Nicely, *New maximal prime gaps and first occurrences*, Mathematics of Computation **68** (1999), 1311–1315. [JSTOR](https://www.jstor.org/stable/2584966)

The reference program is designed for reproducible subrange checks. Its Python sieving loops process every integer, so total work grows with the width of the input interval. The independent historical check with left prime in `[2, 100000)` found 36 collision gaps, agreeing exactly with a direct largest-prime-factor sieve and prime-gap enumeration. The two single-left-prime examples in the commands above reproduce the two-collision case and the first final-decade collision gap. The full search bound in the paper comes from the original completed sweeps. Replaying the CSV verifies all 3,880 listed gaps individually.
