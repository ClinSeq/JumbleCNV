/* Circular binary segmentation core, written from the published method:
   Olshen, Venkatraman, Lucito, Wigler (2004) Biostatistics 5:557 and Venkatraman & Olshen (2007) Bioinformatics
   23:657. For a segment x[1..m] with partial sums S, every pair i < j defines an arc (i, j] of length k = j - i and
   its complement; the two-sample t statistic between arc and complement is maximal where
   D^2 / (k (m - k)) is maximal, D = S[j] - S[i] - k S[m] / m, because the total sum of squares is fixed.
   The pair (i, j) is one split: the complement of the arc (i, j] wraps around the circle and is not
   itself a pair (i', j'] with i' < j', so every arc length min_width .. m - min_width is enumerated. The hybrid
   method's short arcs are those with j - i <= kmax or j - i >= m - kmax (minor arc of at most kmax markers);
   the long arcs are the rest.
   Positions (optional): with a position per marker and a minimum span, only splits whose every resulting piece
   (the arc, and the markers before and after it) extends over at least that span are considered, measured from the
   piece's first marker to its last. Permutations shuffle the values over the fixed positions, so the reference
   distribution respects the same set of splits. */
#include <R.h>
#include <Rinternals.h>
#include <stdint.h>

/* Random numbers of the permutation test, independent of R's generator: xoshiro256** (Blackman and
   Vigna 2018, public-domain reference algorithm) seeded through splitmix64 (Steele, Lea and Flood 2014). Each segment's
   stream is keyed by (seed, offset, length), so segmentation gives the same result whatever the caller's
   random-number state and whatever order segments or chromosomes are processed in. */
typedef struct { uint64_t s[4]; } jrng;

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline uint64_t rotl64(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t jrng_next(jrng *r) {
    uint64_t *s = r->s;
    const uint64_t result = rotl64(s[1] * 5, 7) * 9;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45);
    return result;
}

/* uniform on [0, 1) with 53 random bits */
static double jrng_unif(jrng *r) { return (double) (jrng_next(r) >> 11) * (1.0 / 9007199254740992.0); }

/* key: numeric vector c(seed, offset, length), each a non-negative whole number below 2^53 */
static void jrng_init(jrng *r, SEXP key_) {
    if (length(key_) != 3) error("cbs: key must have three elements");
    const double *k = REAL(key_);
    uint64_t x = (uint64_t) k[0];
    x = splitmix64(&x) ^ (uint64_t) k[1];
    x = splitmix64(&x) ^ (uint64_t) k[2];
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

/* may the segment be split into the arc x[i+1..j] (0-based markers i..j-1) and what lies before and after it?
   Without positions always; with them, when every non-empty piece spans at least min_span */
static inline int arc_ok(const double *pos, double min_span, int m, int i, int j) {
    if (pos == NULL) return 1;
    if (pos[j - 1] - pos[i] < min_span) return 0;
    if (i > 0 && pos[i - 1] - pos[0] < min_span) return 0;
    if (j < m && pos[m - 1] - pos[j] < min_span) return 0;
    return 1;
}

/* maximum of D^2/(k(m-k)) over arcs with length kmin..kmax (both >= 1), recording the arc */
static double max_arcs(const double *S, int m, int kmin, int kmax, int *bi, int *bj,
                       const double *pos, double min_span) {
    double best = -1.0, mean = S[m] / m;
    for (int k = kmin; k <= kmax; k++) {
        double denom = (double) k * (double) (m - k), kmean = k * mean;
        for (int j = k; j <= m; j++) {
            if (!arc_ok(pos, min_span, m, j - k, j)) continue;
            double d = S[j] - S[j - k] - kmean, v = d * d / denom;
            if (v > best) { best = v; *bi = j - k; *bj = j; }
        }
    }
    return best;
}

/* does any arc with length kmin..kmax reach its threshold, thr[k] = v_obs (1 - 1e-12) k (m - k)? The permutation test
   needs only this, not the maximal arc: the same comparison as max_arcs() followed by v >= v_obs (1 - 1e-12), without
   the division per arc, and stopping at the first length that reaches it */
static int any_arc(const double *S, int m, int kmin, int kmax, const double *thr, const double *pos, double min_span) {
    double mean = S[m] / m;
    for (int k = kmin; k <= kmax; k++) {
        double t = thr[k], kmean = k * mean;
        int hit = 0;
        for (int j = k; j <= m; j++) {
            if (!arc_ok(pos, min_span, m, j - k, j)) continue;
            double d = S[j] - S[j - k] - kmean; hit |= (d * d >= t);
        }
        if (hit) return 1;
    }
    return 0;
}

static void partial_sums(const double *x, int m, double *S) {
    S[0] = 0.0;
    for (int i = 0; i < m; i++) S[i + 1] = S[i] + x[i];
}

/* t statistic from the arc value v = D^2/(k(m-k)): B = m v is the between-groups sum of squares,
   t^2 = (m - 2) B / (SST - B) */
static double t_from_value(double v, double sst, int m) {
    double b = m * v, w = sst - b;
    if (w <= 0) return R_PosInf;
    return sqrt((m - 2) * b / w);
}

/* positions: NULL, or a numeric vector as long as x; min_span is then the least extent of any piece of a split */
static const double *positions(SEXP pos_, int m) {
    if (pos_ == R_NilValue) return NULL;
    if (length(pos_) != m) error("cbs: pos must have one position per marker");
    return REAL(pos_);
}

/* .Call entry: statistic of the observed segment.
   Returns c(t_max, i, j, t_short, t_long, sst, v_max) with i, j 0-based change positions (arc is x[i+1..j]);
   t_max is NA when no split is admissible. */
SEXP C_cbs_stat(SEXP x_, SEXP min_width_, SEXP kmax_, SEXP pos_, SEXP min_span_) {
    int m = length(x_), min_width = asInteger(min_width_), kmax = asInteger(kmax_);
    const double *x = REAL(x_);
    const double *pos = positions(pos_, m); double min_span = asReal(min_span_);
    double *S = (double *) R_alloc(m + 1, sizeof(double));
    partial_sums(x, m, S);
    double sst = 0.0, mean = S[m] / m;
    for (int i = 0; i < m; i++) sst += (x[i] - mean) * (x[i] - mean);
    SEXP out = PROTECT(allocVector(REALSXP, 7));
    double *o = REAL(out);
    for (int q = 0; q < 7; q++) o[q] = NA_REAL;
    int kmin = min_width, kend = m - min_width;
    if (kend < kmin) { UNPROTECT(1); return out; }
    int bi = -1, bj = -1, si = -1, sj = -1, li = -1, lj = -1;
    double v_short, v_long = -1.0, v_max;
    if (2 * kmax + 1 >= m - 1 || kmax >= kend) {         /* every arc is short */
        v_short = max_arcs(S, m, kmin, kend, &si, &sj, pos, min_span);
    } else {
        int ti = -1, tj = -1;
        v_short = max_arcs(S, m, kmin, kmax < kend ? kmax : kend, &si, &sj, pos, min_span);
        int lo2 = m - kmax > kmin ? m - kmax : kmin;
        double v2 = max_arcs(S, m, lo2, kend, &ti, &tj, pos, min_span);
        if (v2 > v_short) { v_short = v2; si = ti; sj = tj; }
        if (kmax + 1 <= m - kmax - 1) v_long = max_arcs(S, m, kmax + 1, m - kmax - 1, &li, &lj, pos, min_span);
    }
    if (v_long > v_short) { v_max = v_long; bi = li; bj = lj; } else { v_max = v_short; bi = si; bj = sj; }
    if (v_max < 0) { UNPROTECT(1); return out; }           /* the span rule admits no split */
    o[0] = t_from_value(v_max, sst, m); o[1] = bi; o[2] = bj;
    o[3] = v_short >= 0 ? t_from_value(v_short, sst, m) : NA_REAL;
    o[4] = v_long >= 0 ? t_from_value(v_long, sst, m) : NA_REAL;
    o[5] = sst; o[6] = v_max;
    UNPROTECT(1);
    return out;
}

/* .Call entry: the first n uniforms of the stream for a key (tests and the R reference of the permutation test). */
SEXP C_cbs_unif(SEXP key_, SEXP n_) {
    jrng r; jrng_init(&r, key_);
    int n = asInteger(n_);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    for (int i = 0; i < n; i++) REAL(out)[i] = jrng_unif(&r);
    UNPROTECT(1);
    return out;
}

/* .Call entry: permutation reference distribution with early stopping.
   x: segment values; nperm; min_width; kmax (arcs of length min_width..kmax; pass m/2 for all arcs);
   v_obs: observed arc value to beat; r: number of exceedances at which the null is accepted
   (smallest integer > threshold * nperm); bdry: integer vector of length r, the sequential boundary
   (stop and declare a change after permutation bdry[i] when fewer than i permuted statistics exceeded), or
   length 0 for none; key: c(seed, offset, length) for the segment's own random stream (R's generator is not used).
   Returns c(exceedances, permutations_done, outcome) with outcome 1 = change declared by the boundary,
   0 = null accepted early, -1 = all permutations done. pos, min_span: as for C_cbs_stat. */
SEXP C_cbs_perm(SEXP x_, SEXP nperm_, SEXP min_width_, SEXP kmax_, SEXP v_obs_, SEXP r_, SEXP bdry_, SEXP key_,
                SEXP pos_, SEXP min_span_) {
    int m = length(x_), nperm = asInteger(nperm_), min_width = asInteger(min_width_), kmax = asInteger(kmax_);
    double v_obs = asReal(v_obs_);
    const double *pos = positions(pos_, m); double min_span = asReal(min_span_);
    int r = asInteger(r_), nb = length(bdry_);
    const int *bdry = nb > 0 ? INTEGER(bdry_) : NULL;
    double *y = (double *) R_alloc(m, sizeof(double));
    double *S = (double *) R_alloc(m + 1, sizeof(double));
    double *thr = (double *) R_alloc(m + 1, sizeof(double));
    for (int i = 0; i < m; i++) y[i] = REAL(x_)[i];
    for (int k = 0; k <= m; k++) thr[k] = v_obs * (1 - 1e-12) * ((double) k * (double) (m - k));
    int kmin = min_width, kend = m - min_width;
    int all_short = (2 * kmax + 1 >= m - 1 || kmax >= kend);
    int k1hi = kmax < kend ? kmax : kend, k2lo = m - kmax > kmin ? m - kmax : kmin;
    int exceed = 0, done = 0, outcome = -1, next_b = 0;
    if (kend < kmin) nperm = 0;
    jrng rng; jrng_init(&rng, key_);
    for (int p = 1; p <= nperm; p++) {
        /* Fisher-Yates shuffle */
        for (int i = m - 1; i > 0; i--) {
            int j = (int) (jrng_unif(&rng) * (i + 1));
            double t = y[i]; y[i] = y[j]; y[j] = t;
        }
        partial_sums(y, m, S);
        /* ties count: a permutation reproducing the observed split */
        int e = all_short ? any_arc(S, m, kmin, kend, thr, pos, min_span)
                          : (any_arc(S, m, kmin, k1hi, thr, pos, min_span) || any_arc(S, m, k2lo, kend, thr, pos, min_span));
        if (e) exceed++;
        done = p;
        if (exceed >= r) { outcome = 0; break; }
        if (bdry != NULL) {
            while (next_b < nb && bdry[next_b] < p) next_b++;
            if (next_b < nb && bdry[next_b] == p && exceed < next_b + 1) { outcome = 1; break; }
        }
        if (p % 64 == 0) R_CheckUserInterrupt();
    }
    SEXP out = PROTECT(allocVector(REALSXP, 3));
    REAL(out)[0] = exceed; REAL(out)[1] = done; REAL(out)[2] = outcome;
    UNPROTECT(1);
    return out;
}
