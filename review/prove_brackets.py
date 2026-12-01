"""Prove (PARI isprime: APRCL/ECPP) the bracket endpoints around 2^j.

Usage: python3 prove_brackets.py <residue> <modulus>  -> handles j = residue mod modulus.
Writes one line per j: j width proven_left proven_right
"""
import sys
import time

import cypari2

pari = cypari2.Pari()
pari.allocatemem(10**9)
res, mod = int(sys.argv[1]), int(sys.argv[2])
t0 = time.time()
bad = []
for j in range(1345, 1, -1):
    if j % mod != res:
        continue
    c = pari(f"2^{j}")
    a = pari.precprime(c - 1)
    b = pari.nextprime(c + 1)
    pa, pb = int(pari.isprime(a)), int(pari.isprime(b))
    w = int(b - a)
    if not (pa and pb and w <= 6458):
        bad.append(j)
    print(j, w, pa, pb, flush=True)
print(f"DONE residue {res}: bad={bad} elapsed={time.time()-t0:.0f}s", flush=True)
