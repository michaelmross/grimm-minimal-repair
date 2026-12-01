# Independent checks for "Minimal Repair of Largest Prime Factors in Grimm's Conjecture"

These scripts were written independently of the verifiers in `michaelmross/grimm-minimal-repair`. They read that repository's CSVs as data only. `results.txt` has the captured output of every check (run 2026-11-30, repository commit 71bf939).

| File | What it does | Runtime |
| --- | --- | --- |
| `indep_verify.py` | Re-derives every listed gap in both CSVs. It confirms consecutive-prime endpoints, recomputes all repeated largest-prime-factor classes and decides minimal repair from scratch. It recomputes every census statistic quoted in Section 4 and checks the separation-100 pairs against the short list. | about 1 s |
| `spot_checks.py` | The 24–28 example, the two-change gap, the gaps straddling 10^13, 10^14 and 10^15, the count of 91, and negative tests of `indep_verify.py` | seconds |
| `slack.py` | Number of available replacement primes per one-pair gap. It also lists the both-odd pairs and the pairs where v − u does not divide u. | about 1 s |
| `lpfsieve.c` | Direct segmented largest-prime-factor sieve. It lists every prime gap with left prime below N that contains a repeated largest prime factor. Output lines are `left right q u v`. | about 5 min for N = 10^10 |
| `sieve_collisions_below_1e10.txt` | Output of `./lpfsieve 10000000000` | |
| `compare_sieve_census.py` | Compares the sieve output with the census rows below N | instant |
| `power_brackets.py` | Bracket widths and interior check around 2^j with BPSW-probable endpoints (no PARI needed) | about 1 min |
| `prove_brackets.py` | PARI `isprime` proofs of both bracket endpoints for every j. Run as `prove_brackets.py 0 2` and `prove_brackets.py 1 2` in parallel. | about 29 min on 2 cores |
| `pari_isprime_raw.log` | Raw output of the two proof runs, merged and sorted by j | |
| `make_power_log.py` | Builds the proof table from the raw log. It recomputes the brackets, checks that each width matches the proved bracket, and redoes the interior check. | about 15 s |
| `power_of_two_proofs.tsv` | One row per exponent: endpoint offsets from 2^j, width, proof results and number of diameter-smooth interior rows | |

## Requirements

- Python 3.9 or later with `gmpy2`.
- `cypari2`, which bundles PARI, for `prove_brackets.py` only. The proofs used PARI 2.19.1.
- A C compiler for `lpfsieve.c`: `gcc -O2 -o lpfsieve lpfsieve.c -lm`.

## Commands

```sh
python3 indep_verify.py REPO/census/collisions_below_1e15.csv REPO/shortblock/short_pairs.csv
python3 spot_checks.py
python3 slack.py REPO/census/collisions_below_1e15.csv
./lpfsieve 10000000000 > sieve_collisions_below_1e10.txt
python3 compare_sieve_census.py sieve_collisions_below_1e10.txt REPO/census/collisions_below_1e15.csv 10000000000
python3 power_brackets.py 2 1345
python3 prove_brackets.py 0 2 > proof0.txt &
python3 prove_brackets.py 1 2 > proof1.txt; wait
cat proof0.txt proof1.txt > pari_isprime_raw.log
python3 make_power_log.py pari_isprime_raw.log > power_of_two_proofs.tsv
```

To recheck one row of the table in GP:

```gp
row(j, lo, ro) = isprime(2^j - lo) && isprime(2^j + ro) \
  && precprime(2^j - 1) == 2^j - lo && nextprime(2^j + 1) == 2^j + ro;
```

## Limits

- The proof log records PARI's `isprime` outcomes, which are primality proofs. No certificates were saved. PARI's `primecert` can produce ECPP certificates that others can check quickly with `primecertisvalid`.
- `indep_verify.py` uses strong BPSW, which has no pseudoprimes below 2^64. Every number in both CSVs is below 2^64. The largest is about 1.45 × 10^18.
- The 80,600 table-derived candidates were not regenerated. The von Känel–Matschke and Luca–Najman hosts were not reachable from the environment used here.
- The direct sieve covers left primes below 10^10 only. Coverage of the sweeps above that is not independently checked.
