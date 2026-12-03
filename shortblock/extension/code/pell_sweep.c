/*
 * pell_sweep v2 -- complete enumeration of Q-smooth consecutive pairs (b, b+1) by Lehmer's method.
 *
 * For every squarefree Q-smooth kernel D > 1, expand sqrt(D) as a continued fraction until the
 * period ends (norm +-1 convergent, i.e. Q_{n+1} = 1) or the convergent numerator reaches
 * CAP = 2^capbits.  If the period ends first, the fundamental solution F of X^2 - D Y^2 = 1 is
 * computed exactly with GMP and every X_k < CAP is tested:
 *   odd X   -> "T b"  with b = (X-1)/2 when b and b+1 are Q-smooth
 *   even X  -> "E X"  when X-1 and X+1 are Q-smooth
 * The loop keeps (m_n, Q_n, a_n) as exact 128-bit integers, using
 * Q_{n+1} = Q_{n-1} + a_n (m_n - m_{n+1}), so D never enters it (valid while sqrt(D) < 2^125).
 * The numerator p_n is tracked in double precision only to decide p_n >= CAP.  A band of relative
 * width 1e-9 around CAP is resolved exactly (double recurrence error < 3(n+1)2^-53).
 *
 * Kernels are split into 2^top chunks by the subset of the first `top` primes.  A run can cover
 * part j of k (k a power of two dividing 2^top), so a long sweep can be done in restartable
 * pieces.  Each finished part writes <out>.p<j>of<k>.summary; record files are
 * <out>.p<j>of<k>.t<thread>.  A part without a summary file is incomplete and must be rerun.
 *
 * usage: pell_sweep -Q 137 -cap 464 -threads 8 -out runs/s137 [-part j/k] [-top 13]
 * build: gcc -O3 -march=native -o pell_sweep pell_sweep.c -lgmp -lpthread -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

#define MAXN 8192

static int NP, T;
static unsigned long primes[80];
static int CAPBITS;
static double CAP_LO, CAP_HI;
static atomic_llong next_chunk, chunks_done;
static long long chunk_lo, chunk_hi;

typedef struct {
    int id;
    mpz_t D[82];
    mpz_t s, r, p0, p1, p2, q0, q1, q2, F, X, Xprev, Xnext, tmp, tmp2, tmp3, tmp4, CAP;
    u128 A[MAXN];
    unsigned long long kernels, convergents, smallunit, ambiguous, trecs, erecs;
    FILE *out;
} ctx_t;

static void die(const char *msg) { fprintf(stderr, "error: %s\n", msg); exit(2); }

/* portable u128 <-> mpz (no dependence on the width of unsigned long or of GMP limbs) */
static void u128_to_mpz(mpz_t z, u128 v) {
    uint64_t w[2] = {(uint64_t)v, (uint64_t)(v >> 64)};
    mpz_import(z, 2, -1, sizeof(uint64_t), 0, 0, w);
}

/* values used in the loop must stay below 2^126 so that a_n Q_n <= s + m_n < 2^127 */
static u128 mpz_to_u128(const mpz_t z, size_t maxbits) {
    if (mpz_sgn(z) < 0 || mpz_sizeinbase(z, 2) > maxbits)
        die("kernel too large for the 128-bit loop (valid for Q <= 181)");
    uint64_t w[2] = {0, 0};
    size_t cnt = 0;
    mpz_export(w, &cnt, -1, sizeof(uint64_t), 0, 0, z);
    return ((u128)w[1] << 64) | (u128)w[0];
}

static int is_smooth(ctx_t *c, const mpz_t n) {
    if (mpz_sgn(n) <= 0) return 0;
    mpz_set(c->tmp2, n);
    for (int i = 0; i < NP; i++) {
        if (mpz_cmp_ui(c->tmp2, 1) == 0) return 1;
        if (mpz_divisible_ui_p(c->tmp2, primes[i])) {
            mpz_set_ui(c->tmp, primes[i]);
            mpz_remove(c->tmp2, c->tmp2, c->tmp);
        }
    }
    return mpz_cmp_ui(c->tmp2, 1) == 0;
}

/* exact p_n, q_n into c->p1, c->q1 from stored partial quotients A[0..n] */
static void exact_convergent(ctx_t *c, int n) {
    mpz_set_ui(c->p0, 0); mpz_set_ui(c->p1, 1);
    mpz_set_ui(c->q0, 1); mpz_set_ui(c->q1, 0);
    for (int i = 0; i <= n; i++) {
        u128_to_mpz(c->tmp, c->A[i]);
        mpz_mul(c->p2, c->tmp, c->p1); mpz_add(c->p2, c->p2, c->p0);
        mpz_mul(c->q2, c->tmp, c->q1); mpz_add(c->q2, c->q2, c->q0);
        mpz_swap(c->p0, c->p1); mpz_swap(c->p1, c->p2);
        mpz_swap(c->q0, c->q1); mpz_swap(c->q1, c->q2);
    }
}

static void process(ctx_t *c, const mpz_t D) {
    c->kernels++;
    mpz_sqrtrem(c->s, c->r, D);
    u128 s = mpz_to_u128(c->s, 124);
    i128 m = 0, Q = 1, Qp = 0;
    u128 a = s;
    i128 Q1first = (i128)mpz_to_u128(c->r, 125);   /* Q_1 = D - s^2 <= 2s */
    double P1 = 1.0, P2 = 0.0;
    int n = 0;
    c->A[0] = a;
    for (;;) {
        double ad = (a >> 64) ? (double)a : (double)(uint64_t)a;
        double P = ad * P1 + P2;
        c->convergents++;
        int amb = 0;
        if (P >= CAP_HI) return;
        if (P >= CAP_LO) amb = 1;
        i128 mn1 = (i128)a * Q - m;
        i128 Qn1 = (n == 0) ? Q1first : Qp + (i128)a * (m - mn1);
        if (amb) {
            c->ambiguous++;
            exact_convergent(c, n);
            if (mpz_cmp(c->p1, c->CAP) >= 0) return;
        }
        if (Qn1 == 1) {
            /* p_n^2 - D q_n^2 = (-1)^(n+1) */
            c->smallunit++;
            if (!amb) exact_convergent(c, n);
            if (((n + 1) & 1) == 0) {
                mpz_set(c->F, c->p1);
            } else {
                mpz_mul(c->F, c->p1, c->p1); mpz_mul_2exp(c->F, c->F, 1); mpz_add_ui(c->F, c->F, 1);
            }
            mpz_mul(c->tmp3, c->F, c->F); mpz_sub_ui(c->tmp3, c->tmp3, 1);
            if (!mpz_divisible_p(c->tmp3, D)) die("Pell sanity check failed");
            mpz_set_ui(c->Xprev, 1);
            mpz_set(c->X, c->F);
            while (mpz_cmp(c->X, c->CAP) < 0) {
                if (mpz_odd_p(c->X)) {
                    mpz_sub_ui(c->tmp3, c->X, 1); mpz_fdiv_q_2exp(c->tmp3, c->tmp3, 1);
                    if (is_smooth(c, c->tmp3)) {
                        mpz_add_ui(c->tmp4, c->tmp3, 1);
                        if (is_smooth(c, c->tmp4)) { gmp_fprintf(c->out, "T %Zd\n", c->tmp3); c->trecs++; }
                    }
                } else {
                    mpz_sub_ui(c->tmp3, c->X, 1);
                    if (is_smooth(c, c->tmp3)) {
                        mpz_add_ui(c->tmp4, c->X, 1);
                        if (is_smooth(c, c->tmp4)) { gmp_fprintf(c->out, "E %Zd\n", c->X); c->erecs++; }
                    }
                }
                mpz_mul(c->Xnext, c->F, c->X); mpz_mul_2exp(c->Xnext, c->Xnext, 1); mpz_sub(c->Xnext, c->Xnext, c->Xprev);
                mpz_swap(c->Xprev, c->X); mpz_swap(c->X, c->Xnext);
            }
            return;
        }
        u128 num = s + (u128)mn1;
        u128 Qu = (u128)Qn1;
        u128 an1;
        if (num < (Qu << 1)) an1 = 1;
        else if (num < 3 * Qu) an1 = 2;
        else if (num < (Qu << 2)) an1 = 3;
        else an1 = num / Qu;
        Qp = Q; Q = Qn1; m = mn1; a = an1;
        P2 = P1; P1 = P;
        n++;
        if (n >= MAXN) die("partial quotient buffer overflow");
        c->A[n] = a;
    }
}

static void visit(ctx_t *c, int i) {
    if (i == NP) {
        if (mpz_cmp_ui(c->D[i], 1) != 0) process(c, c->D[i]);
        return;
    }
    mpz_set(c->D[i + 1], c->D[i]);
    visit(c, i + 1);
    mpz_mul_ui(c->D[i + 1], c->D[i], primes[i]);
    visit(c, i + 1);
}

static void *worker(void *arg) {
    ctx_t *c = (ctx_t *)arg;
    for (;;) {
        long long ch = atomic_fetch_add(&next_chunk, 1);
        if (ch >= chunk_hi) break;
        mpz_set_ui(c->D[T], 1);
        for (int i = 0; i < T; i++) if ((ch >> i) & 1) mpz_mul_ui(c->D[T], c->D[T], primes[i]);
        visit(c, T);
        atomic_fetch_add(&chunks_done, 1);
    }
    return NULL;
}

static double now(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
    unsigned long Qmax = 0; int nth = 1, partj = 0, partk = 1; const char *out = NULL;
    CAPBITS = 0; T = 13;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-Q") && i + 1 < argc) Qmax = strtoul(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-cap") && i + 1 < argc) CAPBITS = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-threads") && i + 1 < argc) nth = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-out") && i + 1 < argc) out = argv[++i];
        else if (!strcmp(argv[i], "-top") && i + 1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-part") && i + 1 < argc) {
            if (sscanf(argv[++i], "%d/%d", &partj, &partk) != 2) die("-part expects j/k");
        } else { fprintf(stderr, "usage: %s -Q 137 -cap 464 -threads 8 -out runs/s137 [-part j/k] [-top 13]\n", argv[0]); return 1; }
    }
    if (!Qmax || !CAPBITS || !out || nth < 1) die("need -Q, -cap, -threads and -out");
    if (CAPBITS > 1000) die("cap above 2^1000 is outside the double-precision guard");
    NP = 0;
    for (unsigned long p = 2; p <= Qmax; p++) {
        int ok = 1;
        for (unsigned long d = 2; d * d <= p; d++) if (p % d == 0) { ok = 0; break; }
        if (ok) primes[NP++] = p;
    }
    if (NP > 78) die("too many primes");
    if (T > NP) T = NP;
    long long nchunks = 1LL << T;
    if (partk < 1 || (partk & (partk - 1)) || partk > nchunks || partj < 0 || partj >= partk)
        die("part must be j/k with k a power of two, k <= 2^top, 0 <= j < k");
    chunk_lo = (long long)partj * (nchunks / partk);
    chunk_hi = chunk_lo + nchunks / partk;
    CAP_LO = ldexp(1.0 - 1e-9, CAPBITS);
    CAP_HI = ldexp(1.0 + 1e-9, CAPBITS);
    atomic_store(&next_chunk, chunk_lo);
    atomic_store(&chunks_done, 0);
    char prefix[1024];
    snprintf(prefix, sizeof prefix, "%s.p%dof%d", out, partj, partk);
    fprintf(stderr, "Q=%lu primes=%d cap=2^%d threads=%d part=%d/%d chunks %lld..%lld of %lld\n",
            Qmax, NP, CAPBITS, nth, partj, partk, chunk_lo, chunk_hi - 1, nchunks);
    double t0 = now();
    ctx_t *ctx = calloc(nth, sizeof(ctx_t));
    pthread_t *th = calloc(nth, sizeof(pthread_t));
    if (!ctx || !th) die("out of memory");
    for (int t = 0; t < nth; t++) {
        ctx_t *c = &ctx[t];
        c->id = t;
        for (int i = 0; i <= NP + 1; i++) mpz_init(c->D[i]);
        mpz_inits(c->s, c->r, c->p0, c->p1, c->p2, c->q0, c->q1, c->q2, c->F, c->X, c->Xprev, c->Xnext,
                  c->tmp, c->tmp2, c->tmp3, c->tmp4, c->CAP, NULL);
        mpz_set_ui(c->CAP, 1); mpz_mul_2exp(c->CAP, c->CAP, CAPBITS);
        char fn[1100]; snprintf(fn, sizeof fn, "%s.t%d", prefix, t);
        c->out = fopen(fn, "w");
        if (!c->out) die("cannot open output file (does the output directory exist?)");
        pthread_create(&th[t], NULL, worker, c);
    }
    long long total = chunk_hi - chunk_lo;
    while (atomic_load(&chunks_done) < total) {
        for (int k = 0; k < 60 && atomic_load(&chunks_done) < total; k++) sleep(1);
        long long d = atomic_load(&chunks_done);
        double el = now() - t0;
        if (d > 0 && d < total)
            fprintf(stderr, "  part %d/%d: %lld/%lld chunks, %.0f s elapsed, about %.0f s left\n",
                    partj, partk, d, total, el, el * (total - d) / d);
    }
    unsigned long long K = 0, C = 0, S = 0, Am = 0, TR = 0, ER = 0;
    for (int t = 0; t < nth; t++) {
        pthread_join(th[t], NULL);
        if (fclose(ctx[t].out) != 0) die("error closing output file");
        K += ctx[t].kernels; C += ctx[t].convergents; S += ctx[t].smallunit; Am += ctx[t].ambiguous;
        TR += ctx[t].trecs; ER += ctx[t].erecs;
    }
    double el = now() - t0;
    char line[1024];
    snprintf(line, sizeof line,
             "Q=%lu cap=%d part=%d/%d top=%d threads=%d kernels=%llu convergents=%llu period_below_cap=%llu "
             "ambiguous=%llu twin_records=%llu even_records=%llu seconds=%.1f\n",
             Qmax, CAPBITS, partj, partk, T, nth, K, C, S, Am, TR, ER, el);
    char sfn[1100], tfn[1100];
    snprintf(sfn, sizeof sfn, "%s.summary", prefix);
    snprintf(tfn, sizeof tfn, "%s.summary.tmp", prefix);
    FILE *f = fopen(tfn, "w");
    if (!f || fputs(line, f) < 0 || fclose(f) != 0 || rename(tfn, sfn) != 0) die("cannot write summary");
    fputs(line, stdout);
    return 0;
}
