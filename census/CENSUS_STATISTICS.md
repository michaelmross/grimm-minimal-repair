# Replacement primes in the finite census

From the directory containing the census, run

~~~sh
python census_statistics.py
~~~

In a gap with one repeated pair $u,v$, the script counts the distinct prime divisors of $uv$ outside the largest-prime-factor set of the whole gap. Each of these primes gives a valid one-change repair. When the same prime divides both members, it contributes once to the count.

Among 3,879 one-pair gaps the median count is 12. The counts 1, 2, and 3 occur in 1, 5, and 9 gaps respectively. The only count of 1 occurs at $(23,29)$, where 2 is the sole available replacement prime.

For 3,875 of the 3,881 pairs, $d=v-u$ divides $u$. The identities $u=dk$, $v=d(k+1)$ then exhibit two consecutive integers supported on the primes up to the shared largest prime $q$. The remaining six pairs have both members odd and $v-u=2q$.
