# Direct largest-prime-factor checks

The direct sieve computes the exact largest prime factor of every integer across a specified interval. It identifies primes by $P(n)=n$, examines the intervening composites, and compares each collision with the census CSV. The comparison uses the two bounding primes, both composite integers and the common largest prime factor.

The program divides every multiple of each prime through the square root of the end of a segment, once for each power dividing the multiple. Any residual factor greater than one is then prime and larger than all the prime factors removed from that number. A segment that ends partway through a prime gap carries that gap's rows into the next segment. The calculation uses half-open bounds on the **left prime** and includes the right endpoint needed to close the last gap.

## Replays executed

From the directory containing the script and census CSV, run the following commands. They require Python, NumPy and Numba. The recorded runs used NumPy 2.4.2 and Numba 0.65.1.

~~~sh
python direct_lpf_sieve.py 2 100000000
python direct_lpf_sieve.py 1000000000 1200000000
~~~

| Left-prime range | Prime gaps | Largest endpoint difference | Collision gaps | Equal-factor pairs | Comparison |
| --- | ---: | ---: | ---: | ---: | --- |
| $[2,10^8)$ | 5,761,455 | 220 | 233 | 234 | Exact match |
| $[10^9,1.2\cdot10^9)$ | 9,607,171 | 252 | 22 | 22 | Exact match |

The full replay below $10^{10}$ ran in five contiguous ranges. Each command compares the computed list with the corresponding rows of the same CSV.

~~~sh
python direct_lpf_sieve.py 2 2000000000
python direct_lpf_sieve.py 2000000000 4000000000
python direct_lpf_sieve.py 4000000000 6000000000
python direct_lpf_sieve.py 6000000000 8000000000
python direct_lpf_sieve.py 8000000000 10000000000
~~~

| Left-prime range | Prime gaps | Largest endpoint difference | Collision gaps | Equal-factor pairs | Comparison |
| --- | ---: | ---: | ---: | ---: | --- |
| $[2,2\cdot10^9)$ | 98,222,287 | 292 | 449 | 450 | Exact match |
| $[2\cdot10^9,4\cdot10^9)$ | 91,739,525 | 336 | 67 | 67 | Exact match |
| $[4\cdot10^9,6\cdot10^9)$ | 89,583,556 | 354 | 49 | 49 | Exact match |
| $[6\cdot10^9,8\cdot10^9)$ | 88,238,286 | 330 | 31 | 31 | Exact match |
| $[8\cdot10^9,10^{10})$ | 87,268,857 | 340 | 20 | 20 | Exact match |
| **Full range below $10^{10}$** | **455,052,511** | **354** | **616** | **617** | **Exact match** |

A seven-integer segment test reproduces both pairs in the gap $(265621,265703)$.

~~~sh
python direct_lpf_sieve.py 265621 265622 --block-size 7
~~~

The program accepts other bounds and an alternative catalogue with the --census option. The observed collision list comes from the direct sieve, and the CSV enters only in the final comparison. Runtime grows with the length of the interval.
