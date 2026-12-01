# Prime gaps containing powers of two

For each exponent from 2 through 1345, `power_two_brackets.csv` records the distances from the power of two to its left and right bracket endpoints. For a row `j,a,b,s`, the endpoints are `2^j - a` and `2^j + b`. Their difference is the width, and the diameter of the interval strictly between them is `D = a + b - 2`. The final column counts the interior integers all of whose prime factors are at most `D`.

## Verification record

The reviewer ran PARI 2.19.1 `isprime` through cypari2 on both endpoints for every exponent. The archived raw log records the exponent, width, and two successful primality decisions for each of the 1,344 brackets. The proof table adds the left and right offsets and the smooth-row count. The archived observations are the return values of `isprime`. The scripts can generate fresh primality proofs. [Raw PARI log](../review/pari_isprime_raw.log) · [Endpoint proof table](../review/power_of_two_proofs.tsv) · [Proof script](../review/prove_brackets.py)

We independently reconstructed the offsets with gmpy2 2.3.0 and GMP 6.3.0 and reran the integer sieve on every recorded bracket. Both offsets, both recorded proof flags, the width, and the smooth-row count agree for every exponent. The 1,344 intervals contain 1,216,018 interior positions. The largest width occurs only at exponent 1297, with left offset 1,743 and right offset 4,715. The sieve reproduced the review's total of 1,348 smooth rows and found no repeated largest prime factor. GMP's candidate searches use probable-prime tests. The archived PARI run supplies the endpoint proofs. [Local comparison and sieve output](interior_replay.txt)

We also reran the reviewer's table-building code on the raw proof log, using two threads for the map step. It reproduced the 30,113-byte TSV exactly, with SHA-256 `0522d0f4ad2c5951b7f6878c37f02e0d3e93718884aa09dd121f0bed1ece2dda`. [Table-building script](../review/make_power_log.py)

The earlier check of the 1,161 brackets for exponents 2 through 1162 counted 920,129 interior positions and 1,165 diameter-smooth rows. For exponents 1163 through 1345, a separate sieve of all 2,363,445 positions within distance 6,457 of the centers found that the 183 powers of two were the only integers with all prime factors at most 6,458. This independently covers the interiors of the recorded upper-range brackets.

## Reproduce the calculation

Run the original PARI/GP program from this directory to find the bracketing primes directly, prove endpoint primality with `isprime`, and check the interior of each gap. It takes no CSV input.

```sh
gp -fq verify_power_two.gp
```

To work from the explicit offsets, use Python 3.10 or later. The first command checks all interval interiors, compares their offsets and smooth-row counts with the reviewer's table, and checks the widths and all 2,688 success flags against the raw proof log. The second command reruns PARI/GP primality proofs on the 2,688 endpoints specified in the CSV.

```sh
python verify_brackets.py --review-dir ../review
python verify_brackets.py --prove-endpoints
```

The sieve divides out every prime through `D` and checks the largest prime factors of rows whose cofactor falls to one. Each prime greater than `D` can divide at most one row because any two distinct rows differ by at most `D`. The check on smooth rows therefore excludes a repeated largest prime factor anywhere in the interval.

To reconstruct the manifest in a fresh file, install gmpy2 2.3.0 or later and run the command below. The SHA-256 digest of the archived CSV with LF line endings is `54b8c9527249148576d69c9e609313cef2c926f23169eb5d05f5ceab3fa71b4b`.

```sh
python verify_brackets.py --reconstruct reconstructed.csv
```
