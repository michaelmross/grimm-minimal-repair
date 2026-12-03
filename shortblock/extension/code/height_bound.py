"""
Height bound for consecutive Q-smooth integers a, a+1 by lattice reduction, iterated.

Lattice: rows (e_i, t_i), t_i = floor(2^K ln p_i).  If a >= 2^K and H >= log2(a+1), the vector
from e = v(a+1) - v(a) has squared length <= 4H^2 + (4H+1)^2.  Any nonzero lattice vector has
squared length >= min_i |b_i*|^2 = min_i d_i/d_{i-1} (leading Gram determinants of any basis).
So min_i d_i/d_{i-1} > 4H^2 + (4H+1)^2 proves a < 2^K, i.e. log2(a+1) <= K.

Rigor: the LLL output basis is checked to equal U*B with U integral and det U = +-1; the
Gram determinants are computed exactly by fraction-free (Bareiss) elimination.
Initial bound: Lehmer, Theorem 7: ln a < M(2+ln(8P)) sqrt(2P) - ln 4 with M = max(3, (q+1)/2),
where P is the product of the primes up to Q and q = Q is the largest of them.

usage: python3 height_bound.py Q
"""
import sys, time
import mpmath
from fpylll import IntegerMatrix, LLL


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def bareiss_leading_minors(M):
    n = len(M)
    A = [row[:] for row in M]
    d, prev = [], 1
    for k in range(n):
        piv = A[k][k]
        assert piv > 0
        d.append(piv)
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = piv * A[i][j] - A[i][k] * A[k][j]
                assert num % prev == 0
                A[i][j] = num // prev
        prev = piv
    return d


def det_int(M):
    n = len(M)
    A = [row[:] for row in M]
    prev, sign = 1, 1
    for k in range(n):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[k][k] * A[i][j] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def certify(primes, K, H):
    n = len(primes)
    mpmath.mp.prec = K + 80
    t = [int(mpmath.floor(mpmath.ldexp(mpmath.log(p), K))) for p in primes]
    B = [[1 if j == i else 0 for j in range(n)] + [t[i]] for i in range(n)]
    Bm = IntegerMatrix.from_matrix(B)
    U = IntegerMatrix.identity(n)
    LLL.reduction(Bm, U)
    R = [[Bm[i, j] for j in range(n + 1)] for i in range(n)]
    Ul = [[U[i, j] for j in range(n)] for i in range(n)]
    # R == U*B exactly, and U unimodular
    for i in range(n):
        for j in range(n + 1):
            assert R[i][j] == sum(Ul[i][k] * B[k][j] for k in range(n))
    assert abs(det_int(Ul)) == 1
    G = [[sum(R[i][k] * R[j][k] for k in range(n + 1)) for j in range(n)] for i in range(n)]
    d = bareiss_leading_minors(G)
    ratios = [d[0]] + [d[i] // d[i - 1] for i in range(1, n)]   # floors of |b_i*|^2
    m = min(ratios)
    need = 4 * H * H + (4 * H + 1) ** 2
    return m, need, m > need


if __name__ == '__main__':
    Q = int(sys.argv[1])
    ps = primes_upto(Q)
    P = 1
    for p in ps:
        P *= p
    mpmath.mp.prec = 200
    M = max(3, (ps[-1] + 1) // 2)
    lna = M * (2 + mpmath.log(8 * P)) * mpmath.sqrt(2 * P) - mpmath.log(4)
    H = int(mpmath.ceil(lna / mpmath.log(2))) + 2          # log2(a+1) <= H
    print(f'Q={Q}: {len(ps)} primes, Lehmer with M={M} gives log2(a+1) < 2^{H.bit_length()}')
    K = None
    # stage 1: smallest K (step 100) that certifies against the Lehmer bound
    n = len(ps)
    K = int((2 * H.bit_length() + 5) * n / 2)
    while True:
        t0 = time.time()
        m, need, ok = certify(ps, K, H)
        print(f'  K={K}: min |b*|^2 ~ 2^{m.bit_length()-1}, need > 2^{need.bit_length()-1}: {ok} ({time.time()-t0:.1f}s)')
        if ok:
            break
        K += 200
    H = K
    # later stages: shrink K while it still certifies against the previous bound
    while True:
        best = None
        Kt = max(50, int((2 * (4 * H).bit_length() + 6) * n / 2))
        while Kt < H:
            m, need, ok = certify(ps, Kt, H)
            if ok:
                best = (Kt, m)
                break
            Kt += 10
        if best is None:
            break
        print(f'  with H={H}: K={best[0]} certifies (min |b*|^2 ~ 2^{best[1].bit_length()-1})')
        if best[0] >= H:
            break
        H = best[0]
    print(f'RESULT Q={Q}: consecutive Q-smooth a, a+1 satisfy a < 2^{H}')
