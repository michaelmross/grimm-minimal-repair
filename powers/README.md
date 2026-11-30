# Prime gaps containing powers of two

Run the following command in this directory with PARI/GP 2.15 or later. The script checks all 1,344 exponents from 2 through 1345. It requires no external tables.

```sh
gp -fq verify_power_two.gp
```

For each exponent the script finds candidate primes on opposite sides of `2^j` and proves both endpoints prime with `isprime`. It checks that the bracket width is at most 6,458. Each prime larger than the interior diameter `D = right - left - 2` divides at most one interior integer. The script therefore sieves each interior row by the primes through `D`, records the largest factor of every fully divided row, and checks these factors for repetitions. A successful run prints `PASS: 1344 brackets` followed by the width and smooth-row totals. A failed check reports the exponent and exits with status 1. [PARI arithmetic functions](https://pari.math.u-bordeaux.fr/dochtml/html/Arithmetic_functions.html)

If the sole repeated largest-prime-factor pair in a gap has an even member, that member can take 2 whenever 2 is unused. Failure of this repair therefore requires a power of two in the gap. The bracket check excludes exponents through 1345 for this configuration.

## Checks performed during manuscript preparation

The research note reports independent primality and interior checks through exponent 1345. In preparing this supplement, we rechecked the interiors of the 1,161 archived brackets for exponents 2 through 1162. Among 920,129 interior positions, 1,165 had largest prime factor at most the corresponding diameter. No such prime factor repeated within a bracket. The largest archived width over this range was 6,270.

For exponents 1163 through 1345, we separately sieved all integers at distance at most 6,457 from each power of two by the primes through 6,458. Of 2,363,445 positions, only the 183 centers were 6,458-smooth. This covers the interiors of all the reported upper-range brackets. PARI/GP was unavailable in the preparation environment, so the GP program supplied here has not been executed there. Its full replay performs the endpoint proofs as well as the interior checks.
