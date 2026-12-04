"""
Height bounds by lattice reduction, iterated, for two families of Q-smooth pairs:

  h = 1: consecutive integers a, a+1        conclusion  a < 2^K
  h = 2: odd integers u, u+2                conclusion  u + 2 <= 2^K

Lattice: rows (e_i, t_i), t_i = floor(2^K ln p_i).  Put e_p = v_p(larger) - v_p(smaller) and let
H >= log2 of the larger member, so sum |e_p| <= 2H.  If a >= 2^K (h = 1) or u + 2 > 2^K (h = 2,
K >= 2), then 2^K * sum e_p ln p is at most 1 (h = 1) or below 3 (h = 2), so |sum e_p t_p| <= 4H + 1
and the vector (e, sum e_p t_p) has squared length <= 4H^2 + (4H+1)^2.  Any nonzero lattice vector
has squared length >= min_i |b_i*|^2 = min_i d_i/d_{i-1} (leading Gram determinants of any basis).
So min_i d_i/d_{i-1} > 4H^2 + (4H+1)^2 proves the conclusion, and K becomes the next H.

Rigor: every t_i is checked against an interval enclosure of 2^K ln p_i (mpmath.iv at K + 80 bits)
that lies inside [t_i, t_i + 1); the LLL output basis is checked to equal U*B with U integral and
det U = +-1; the Gram determinants are computed exactly by fraction-free (Bareiss) elimination.

Initial bound:
  h = 1: Lehmer, Theorem 7: ln a < M(2+ln(8P)) sqrt(2P) - ln 4 with M = max(3, (q+1)/2),
         where P is the product of the primes up to Q and q = Q is the largest of them.
  h = 2: Matveev (2000), Corollary 2.3, with D = 1: Lambda = (u+2)/u - 1 = 2/u is a product of
         n = pi(Q) prime powers minus 1, so log(2/u) > -C (1 + log B) with
         C = 1.4 * 30^(n+3) * n^4.5 * prod_{p<=Q} log p and B = log2(u+2) >= max |e_p|.
         As u >= (u+2)/3, L = log2(u+2) satisfies L < f(L) = (log 6 + C(1 + log L))/log 2;
         f(L) - L decreases for L > C/log 2, so L < H0 for any H0 > C/log 2 with f(H0) < H0.

usage: python3 height_bound.py Q [h]        (h = 1 by default)
"""
import sys, time
import mpmath
from mpmath import iv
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
    iv.prec = K + 80
    for p, ti in zip(primes, t):                 # certify t_i = floor(2^K ln p) by interval arithmetic
        x = iv.log(iv.mpf(p)) * iv.mpf(2) ** K
        assert x.a >= ti and x.b < ti + 1, f'cannot certify floor(2^{K} ln {p})'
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


def lehmer_start(ps):
    P = 1
    for p in ps:
        P *= p
    mpmath.mp.prec = 200
    M = max(3, (ps[-1] + 1) // 2)
    lna = M * (2 + mpmath.log(8 * P)) * mpmath.sqrt(2 * P) - mpmath.log(4)
    H = int(mpmath.ceil(lna / mpmath.log(2))) + 2          # log2(a+1) <= H
    return H, f'Lehmer with M={M} gives log2(a+1) < 2^{H.bit_length()}'


def matveev_start(ps):
    n = len(ps)
    mpmath.mp.prec = 400
    C = mpmath.mpf(14) / 10 * mpmath.mpf(30) ** (n + 3) * mpmath.mpf(n) ** 4 * mpmath.sqrt(n)
    for p in ps:
        C *= mpmath.log(p)
    C *= 1 + mpmath.mpf(2) ** -100                         # round the constant up
    ln2 = mpmath.log(2)
    f = lambda L: (mpmath.log(6) + C * (1 + mpmath.log(L))) / ln2
    L = 100 * C / ln2
    for _ in range(200):                                   # contraction for L > C/log 2
        L = f(L)
    H = int(mpmath.ceil(L)) + 1
    assert H > C / ln2 and f(H) < H                         # so log2(u+2) < H
    return H, f'Matveev gives log2(u+2) < 2^{H.bit_length()} (C ~ 2^{int(mpmath.log(C, 2))})'


def run(Q, h):
    ps = primes_upto(Q)
    n = len(ps)
    H, how = lehmer_start(ps) if h == 1 else matveev_start(ps)
    print(f'Q={Q}: {n} primes, {how}')
    # stage 1: smallest K (step 200) that certifies against the initial bound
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
    if h == 1:
        print(f'RESULT Q={Q}: consecutive Q-smooth a, a+1 satisfy a < 2^{H}')
    else:
        print(f'RESULT Q={Q}: odd Q-smooth u, u+2 satisfy u+2 <= 2^{H}')


if __name__ == '__main__':
    Q = int(sys.argv[1])
    h = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    assert h in (1, 2)
    run(Q, h)
