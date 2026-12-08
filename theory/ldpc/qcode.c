/* qcode.c: GF(2) tools for two-block group-algebra CSS codes (Lin-Pryadko / bivariate bicycle type).
 *
 * Qubits: left (L,g) = g, right (R,g) = m + g, g in G (|G| = m, n = 2m).
 *   X-check h: {(L, h+a) : a in A} u {(R, h+b) : b in B}            (H_X = [A | B])
 *   Z-check h: {(L, h-b) : b in B} u {(R, h-a) : a in A}            (H_Z = [B^T | A^T])
 * All distances are X-distances; for these codes d_X = d_Z (inversion automorphism plus block swap).
 *
 * analyze():  ranks, k, a Z-logical basis, and a random-information-set upper bound on d (QDistRnd style).
 * dfs_cert(): exact branch-and-bound search for an X-logical of weight <= W containing a given anchor qubit.
 *   Completeness (proved in report/ldpc_census_20261208.md section 1): a minimum-weight logical c* contains, after a
 *   translation, the anchor; every proper subset of c* reached on the way is not a codeword, and c* meets every
 *   X-check in at most half its weight. Branching on an unsatisfied Z-check over its undecided qubits (earlier ones
 *   excluded) reaches c*.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
#define WMAX 32   /* up to 2048 qubits */

static inline int popc(u64 x) { return __builtin_popcountll(x); }

/* ---------------------------------------------------------------- RNG (xoshiro256**) */
static u64 rs[4];
static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }
static u64 rnd(void) {
    u64 r = rotl(rs[1] * 5, 7) * 9, t = rs[1] << 17;
    rs[2] ^= rs[0]; rs[3] ^= rs[1]; rs[1] ^= rs[2]; rs[0] ^= rs[3]; rs[2] ^= t; rs[3] = rotl(rs[3], 45);
    return r;
}
static void seed(u64 s) { for (int i = 0; i < 4; i++) { s += 0x9E3779B97F4A7C15ULL; u64 z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; rs[i] = z ^ (z >> 31); } }

/* ---------------------------------------------------------------- matrices */
static void build(int m, const int *add, const int *neg, const int *A, int wa, const int *B, int wb,
                  u64 *HX, u64 *HZ, int W) {
    memset(HX, 0, sizeof(u64) * m * W); memset(HZ, 0, sizeof(u64) * m * W);
    for (int h = 0; h < m; h++) {
        u64 *x = HX + (size_t)h * W, *z = HZ + (size_t)h * W;
        for (int i = 0; i < wa; i++) { int q = add[h * m + A[i]];            x[q >> 6] ^= 1ULL << (q & 63); }
        for (int i = 0; i < wb; i++) { int q = m + add[h * m + B[i]];        x[q >> 6] ^= 1ULL << (q & 63); }
        for (int i = 0; i < wb; i++) { int q = add[h * m + neg[B[i]]];       z[q >> 6] ^= 1ULL << (q & 63); }
        for (int i = 0; i < wa; i++) { int q = m + add[h * m + neg[A[i]]];   z[q >> 6] ^= 1ULL << (q & 63); }
    }
}

/* RREF with columns visited in order[]; returns rank, pivcol[r]. */
static int rref(u64 *M, int nr, int nc, int W, const int *order, int *pivcol) {
    int r = 0;
    for (int ci = 0; ci < nc && r < nr; ci++) {
        int c = order ? order[ci] : ci, w = c >> 6; u64 bit = 1ULL << (c & 63);
        int p = -1;
        for (int i = r; i < nr; i++) if (M[(size_t)i * W + w] & bit) { p = i; break; }
        if (p < 0) continue;
        if (p != r) for (int j = 0; j < W; j++) { u64 t = M[(size_t)p * W + j]; M[(size_t)p * W + j] = M[(size_t)r * W + j]; M[(size_t)r * W + j] = t; }
        u64 *R = M + (size_t)r * W;
        for (int i = 0; i < nr; i++) if (i != r && (M[(size_t)i * W + w] & bit)) { u64 *X = M + (size_t)i * W; for (int j = 0; j < W; j++) X[j] ^= R[j]; }
        pivcol[r++] = c;
    }
    return r;
}

/* kernel basis of an RREF matrix (rank r) -> out rows (nc - r), returns count */
static int kernel(const u64 *M, int r, int nc, int W, const int *pivcol, u64 *out) {
    static char isp[WMAX * 64];
    memset(isp, 0, nc);
    for (int i = 0; i < r; i++) isp[pivcol[i]] = 1;
    int cnt = 0;
    for (int f = 0; f < nc; f++) {
        if (isp[f]) continue;
        u64 *v = out + (size_t)cnt * W; memset(v, 0, sizeof(u64) * W);
        v[f >> 6] |= 1ULL << (f & 63);
        for (int i = 0; i < r; i++) if (M[(size_t)i * W + (f >> 6)] >> (f & 63) & 1) v[pivcol[i] >> 6] |= 1ULL << (pivcol[i] & 63);
        cnt++;
    }
    return cnt;
}

static inline int lowbit(const u64 *v, int W) { for (int j = 0; j < W; j++) if (v[j]) return j * 64 + __builtin_ctzll(v[j]); return -1; }

/* logical basis: vectors of kerS not in rowspace(T). T is modified. Returns count, rows in out. */
static int logicals(u64 *T, int nt, const u64 *kerS, int nk, int nc, int W, u64 *out) {
    int *piv = malloc(sizeof(int) * (nt + nk));
    u64 *basis = malloc(sizeof(u64) * (size_t)(nt + nk) * W);
    int nb = 0, nl = 0;
    u64 v[WMAX];
    for (int s = 0; s < nt + nk; s++) {
        const u64 *src = s < nt ? T + (size_t)s * W : kerS + (size_t)(s - nt) * W;
        memcpy(v, src, sizeof(u64) * W);
        for (int b = 0; b < nb; b++) if (v[piv[b] >> 6] >> (piv[b] & 63) & 1) { u64 *B = basis + (size_t)b * W; for (int j = 0; j < W; j++) v[j] ^= B[j]; }
        int lb = lowbit(v, W);
        if (lb < 0) continue;
        memcpy(basis + (size_t)nb * W, v, sizeof(u64) * W); piv[nb++] = lb;
        if (s >= nt) { memcpy(out + (size_t)nl * W, v, sizeof(u64) * W); nl++; }
    }
    free(piv); free(basis);
    return nl;
}

static inline int is_logical(const u64 *c, const u64 *L, int k, int W) {
    for (int j = 0; j < k; j++) { int p = 0; const u64 *z = L + (size_t)j * W; for (int t = 0; t < W; t++) p ^= popc(c[t] & z[t]); if (p & 1) return 1; }
    return 0;
}

/* analyze: returns k (>=0); fills zlog (k x W words, caller allocates n*W), dub (upper bound, 0 if k=0), best support.
 * isd_iters: number of random information sets. */
static int stop_at = 0;
void set_stop_at(int s) { stop_at = s; }

int analyze(int m, const int *add, const int *neg, const int *A, int wa, const int *B, int wb,
            int isd_iters, u64 sd, int *out, u64 *zlog, u64 *best) {
    int n = 2 * m, W = (n + 63) >> 6;
    u64 *HX = malloc(sizeof(u64) * m * W), *HZ = malloc(sizeof(u64) * m * W);
    build(m, add, neg, A, wa, B, wb, HX, HZ, W);
    int *pc = malloc(sizeof(int) * n);
    u64 *HXr = malloc(sizeof(u64) * m * W), *HZr = malloc(sizeof(u64) * m * W);
    memcpy(HXr, HX, sizeof(u64) * m * W); memcpy(HZr, HZ, sizeof(u64) * m * W);
    int rX = rref(HXr, m, n, W, NULL, pc);
    int rZ = rref(HZr, m, n, W, NULL, pc);
    int k = n - rX - rZ;
    out[0] = k; out[1] = rX; out[2] = rZ; out[3] = 0;
    if (k <= 0 || isd_iters < 0) { free(HX); free(HZ); free(pc); free(HXr); free(HZr); return k; }
    /* Z-logicals: ker(H_X) mod rowspace(H_Z) */
    u64 *kX = malloc(sizeof(u64) * (size_t)n * W);
    memcpy(HXr, HX, sizeof(u64) * m * W); rX = rref(HXr, m, n, W, NULL, pc);
    int nkX = kernel(HXr, rX, n, W, pc, kX);
    memcpy(HZr, HZ, sizeof(u64) * m * W);
    int kz = logicals(HZr, m, kX, nkX, n, W, zlog);
    out[3] = kz;
    /* generator of ker(H_Z) for ISD */
    memcpy(HZr, HZ, sizeof(u64) * m * W); rZ = rref(HZr, m, n, W, NULL, pc);
    u64 *Gz = malloc(sizeof(u64) * (size_t)n * W);
    int K = kernel(HZr, rZ, n, W, pc, Gz);
    u64 *G = malloc(sizeof(u64) * (size_t)K * W);
    int *order = malloc(sizeof(int) * n), *rw = malloc(sizeof(int) * (K + 1));
    int dub = n + 1, pairs = isd_iters > 0 && (sd & 1ULL << 63) == 0;
    seed(sd);
    for (int it = 0; it < isd_iters; it++) {
        if (dub <= stop_at) break;
        for (int i = 0; i < n; i++) order[i] = i;
        for (int i = n - 1; i > 0; i--) { int j = rnd() % (i + 1); int t = order[i]; order[i] = order[j]; order[j] = t; }
        memcpy(G, Gz, sizeof(u64) * (size_t)K * W);
        rref(G, K, n, W, order, pc);
        for (int i = 0; i < K; i++) {
            u64 *g = G + (size_t)i * W; int w = 0;
            for (int t = 0; t < W; t++) w += popc(g[t]);
            rw[i] = w;
            if (w < dub && is_logical(g, zlog, kz, W)) { dub = w; memcpy(best, g, sizeof(u64) * W); }
        }
        if (pairs) {   /* Lee-Brickell p = 2: sums of two rows (each row carries exactly one information-set column) */
            u64 v[WMAX];
            for (int i = 0; i < K; i++) {
                if (rw[i] > 2 * dub) continue;
                u64 *gi = G + (size_t)i * W;
                for (int j = i + 1; j < K; j++) {
                    u64 *gj = G + (size_t)j * W; int w = 0;
                    for (int t = 0; t < W; t++) w += popc(gi[t] ^ gj[t]);
                    if (w < dub) { for (int t = 0; t < W; t++) v[t] = gi[t] ^ gj[t];
                        if (is_logical(v, zlog, kz, W)) { dub = w; memcpy(best, v, sizeof(u64) * W); } }
                }
            }
        }
    }
    out[4] = dub;
    free(HX); free(HZ); free(pc); free(HXr); free(HZr); free(kX); free(Gz); free(G); free(order); free(rw);
    return k;
}

/* ---------------------------------------------------------------- exact search */
static int n_, nz_, nx_, kz_, LW_, Wcap, maxcw, found, aborted;
static const int *zoff, *zidx, *qzoff, *qzidx, *qxoff, *qxidx, *xhalf;
static char *dec;               /* 0 undecided, 1 in S, 2 excluded */
static unsigned char *par;      /* Z-check parity */
static int *xov;                /* X-check overlap */
static int *ulist, *upos, nun;  /* unsatisfied Z-checks */
static u64 *lmq, lmask[8];      /* per-qubit logical parity masks (k <= 512) */
static int wt, *supp, bestw, *bestsupp;
static long long nodes, nodelim;
static int split_depth, split_id, split_mod; static long long split_ctr;
static int fixedW;              /* 1: certification mode (stop at first logical <= Wcap) */
static int bound_mode = 0;      /* 1: fractional cover bound */
void set_bound_mode(int b) { bound_mode = b; }

static inline void toggle(int t) {
    par[t] ^= 1;
    if (par[t]) { upos[t] = nun; ulist[nun++] = t; }
    else { int p = upos[t], last = ulist[--nun]; ulist[p] = last; upos[last] = p; }
}
static inline int can_add(int q) { for (int i = qxoff[q]; i < qxoff[q + 1]; i++) if (xov[qxidx[i]] + 1 > xhalf[qxidx[i]]) return 0; return 1; }
static inline void addq(int q) {
    dec[q] = 1; supp[wt++] = q;
    for (int i = qzoff[q]; i < qzoff[q + 1]; i++) toggle(qzidx[i]);
    for (int i = qxoff[q]; i < qxoff[q + 1]; i++) xov[qxidx[i]]++;
    for (int j = 0; j < LW_; j++) lmask[j] ^= lmq[(size_t)q * LW_ + j];
}
static inline void remq(int q) {
    dec[q] = 0; wt--;
    for (int i = qzoff[q]; i < qzoff[q + 1]; i++) toggle(qzidx[i]);
    for (int i = qxoff[q]; i < qxoff[q + 1]; i++) xov[qxidx[i]]--;
    for (int j = 0; j < LW_; j++) lmask[j] ^= lmq[(size_t)q * LW_ + j];
}

static void rec(int depth) {
    if (aborted || (fixedW && found)) return;
    if (++nodes > nodelim) { aborted = 1; return; }
    if (nun == 0) {
        int lg = 0; for (int j = 0; j < LW_; j++) if (lmask[j]) lg = 1;
        if (lg && wt <= Wcap) {
            found = 1; bestw = wt; memcpy(bestsupp, supp, sizeof(int) * wt);
            if (!fixedW) Wcap = wt - 1;
        }
        return;   /* stabilizer: prune (a lighter logical would exist) */
    }
    if (wt + (nun + maxcw - 1) / maxcw > Wcap) return;
    /* MRV: unsatisfied check with fewest undecided qubits; with bound_mode 1 also the fractional cover bound
       sum_t 1/m_t over unsatisfied checks t, m_t = max over undecided q in t of #unsatisfied checks at q.
       Any completion S' covers every unsatisfied check, and sum_t 1/m_t <= sum_{q in S'} sum_{t ni q} 1/m_t <= |S'|. */
    int bc = -1, bu = 1 << 30;
    double lb = 0.0;
    for (int i = 0; i < nun; i++) {
        int t = ulist[i], u = 0, mt = 0;
        for (int j = zoff[t]; j < zoff[t + 1]; j++) {
            int q = zidx[j];
            if (dec[q]) continue;
            u++;
            if (bound_mode) { int c = 0; for (int r = qzoff[q]; r < qzoff[q + 1]; r++) c += par[qzidx[r]]; if (c > mt) mt = c; }
        }
        if (u == 0) return;
        if (bound_mode) lb += 1.0 / mt;
        if (u < bu) { bu = u; bc = t; if (u <= 1 && !bound_mode) break; }
    }
    if (bound_mode && wt + (int)ceil(lb - 1e-9) > Wcap) return;
    if (split_mod > 1 && depth == split_depth) { long long c = split_ctr++; if (c % split_mod != split_id) return; }
    int excl[64], ne = 0;
    for (int j = zoff[bc]; j < zoff[bc + 1]; j++) {
        int q = zidx[j];
        if (dec[q]) continue;
        if (can_add(q)) { addq(q); rec(depth + 1); remq(q); }
        if (aborted || (fixedW && found)) break;
        dec[q] = 2; excl[ne++] = q;
    }
    for (int i = 0; i < ne; i++) dec[excl[i]] = 0;
}

/* returns: 1 found (weight in res[0], support in res_supp), 0 none <= W (complete), -1 aborted.
 * res[1] = nodes. pre_excl: n chars (1 = excluded). */
int dfs_cert(int n, int nz, const int *zoff_, const int *zidx_, const int *qzoff_, const int *qzidx_,
             int nx, const int *qxoff_, const int *qxidx_, const int *xhalf_,
             int kz, const u64 *zlog, int anchor, const char *pre_excl, int W, int fixed,
             long long nlim, int sdepth, int sid, int smod, long long *res, int *res_supp) {
    n_ = n; nz_ = nz; nx_ = nx; kz_ = kz; zoff = zoff_; zidx = zidx_; qzoff = qzoff_; qzidx = qzidx_;
    qxoff = qxoff_; qxidx = qxidx_; xhalf = xhalf_;
    int Wd = (n + 63) >> 6; LW_ = (kz + 63) >> 6; if (LW_ > 8) return -2;
    maxcw = 1; for (int q = 0; q < n; q++) if (qzoff[q + 1] - qzoff[q] > maxcw) maxcw = qzoff[q + 1] - qzoff[q];
    dec = calloc(n, 1); par = calloc(nz, 1); xov = calloc(nx, sizeof(int)); ulist = malloc(sizeof(int) * nz);
    upos = malloc(sizeof(int) * nz); supp = malloc(sizeof(int) * (n + 1)); bestsupp = malloc(sizeof(int) * (n + 1));
    lmq = calloc((size_t)n * LW_, sizeof(u64));
    for (int j = 0; j < kz; j++) for (int q = 0; q < n; q++) if (zlog[(size_t)j * Wd + (q >> 6)] >> (q & 63) & 1) lmq[(size_t)q * LW_ + (j >> 6)] |= 1ULL << (j & 63);
    memset(lmask, 0, sizeof lmask);
    for (int q = 0; q < n; q++) if (pre_excl[q]) dec[q] = 2;
    nun = 0; wt = 0; nodes = 0; nodelim = nlim; found = 0; aborted = 0; Wcap = W; fixedW = fixed; bestw = -1;
    split_depth = sdepth; split_id = sid; split_mod = smod; split_ctr = 0;
    int rv;
    if (dec[anchor]) rv = 0;
    else { addq(anchor); rec(1); remq(anchor); rv = aborted ? -1 : (found ? 1 : 0); }
    if (found) { res[0] = bestw; memcpy(res_supp, bestsupp, sizeof(int) * bestw); } else res[0] = -1;
    if (found && aborted) rv = 2;  /* found something but search incomplete (B&B mode) */
    res[1] = nodes; res[2] = split_ctr;
    free(dec); free(par); free(xov); free(ulist); free(upos); free(supp); free(bestsupp); free(lmq);
    return rv;
}
