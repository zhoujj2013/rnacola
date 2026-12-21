/*
 * stats.c -- Fisher exact test and Benjamini-Hochberg correction
 *
 * The Fisher exact test sums the hypergeometric distribution directly, aligned
 * with the definition of scipy.stats.fisher_exact:
 *   P(X = k) = C(r1, k) * C(r2, c1 - k) / C(n, c1)
 * where r1 = a + b (inside community), r2 = c + d (outside community), c1 = a + c (target genes).
 *
 * To avoid overflow with large counts, combinations are computed via log-gamma (lgamma).
 */

#include "stats.h"

#include "common.h"

#include <math.h>

/* log(C(n, k)) */
static double log_choose(double n, double k)
{
    if (k < 0 || k > n) return -INFINITY;
    return lgamma(n + 1.0) - lgamma(k + 1.0) - lgamma(n - k + 1.0);
}

/*
 * Hypergeometric probability P(X = k).
 * All parameters are integers, but computed in double to reuse lgamma.
 */
static double hypergeom_pmf(double k, double r1, double r2, double c1, double n)
{
    if (k < 0) return 0.0;
    if (k > r1) return 0.0;
    if (c1 - k < 0) return 0.0;
    if (c1 - k > r2) return 0.0;

    double logp = log_choose(r1, k) + log_choose(r2, c1 - k) - log_choose(n, c1);
    return exp(logp);
}

double fisher_exact(int a, int b, int c, int d,
                    FisherAlt alt, double *odds_ratio_out)
{
    /* ---- odds ratio ---- */

    double or_val;
    if (b == 0 && c == 0) {
        or_val = NAN;                       /* 0/0; scipy returns nan */
    } else if (b == 0) {
        or_val = INFINITY;                  /* a*d / 0 */
    } else if (c == 0) {
        or_val = 0.0;                       /* 0 / (b*c) */
    } else {
        or_val = ((double)a * (double)d) / ((double)b * (double)c);
    }

    if (odds_ratio_out) *odds_ratio_out = or_val;

    /* ---- Edge cases ---- */

    double r1 = (double)(a + b);
    double r2 = (double)(c + d);
    double c1 = (double)(a + c);
    double n = r1 + r2;

    if (n <= 0) return 1.0;

    /* Lower and upper bounds of X */
    int k_min = (int)fmax(0.0, c1 - r2);
    int k_max = (int)fmin(r1, c1);

    if (k_min > k_max) return 1.0;

    double p;

    if (alt == ALT_TWO_SIDED) {
        /*
         * scipy two-sided definition: sum probabilities of all outcomes whose
         * probability is <= the observed one (not clamped to 1).
         */
        double p_obs = hypergeom_pmf((double)a, r1, r2, c1, n);
        p = 0.0;
        for (int k = k_min; k <= k_max; k++) {
            double pk = hypergeom_pmf((double)k, r1, r2, c1, n);
            if (pk <= p_obs * (1.0 + 1e-7)) p += pk;
        }
    } else if (alt == ALT_GREATER) {
        /* P(X >= a) */
        p = 0.0;
        for (int k = a; k <= k_max; k++) {
            p += hypergeom_pmf((double)k, r1, r2, c1, n);
        }
    } else {
        /* P(X <= a) */
        p = 0.0;
        for (int k = k_min; k <= a; k++) {
            p += hypergeom_pmf((double)k, r1, r2, c1, n);
        }
    }

    if (p > 1.0) p = 1.0;
    if (p < 0.0) p = 0.0;

    return p;
}

/* ============================================================
 * Benjamini-Hochberg
 * ============================================================ */

typedef struct {
    double p;
    size_t idx;
} PB;

static int cmp_pb(const void *x, const void *y)
{
    double a = ((const PB *)x)->p;
    double b = ((const PB *)y)->p;
    if (a < b) return -1;
    if (a > b) return 1;
    /* Stable sort by original index when p-values tie */
    size_t ia = ((const PB *)x)->idx;
    size_t ib = ((const PB *)y)->idx;
    return (ia < ib) ? -1 : (ia > ib ? 1 : 0);
}

void fdr_bh(const double *pvals, size_t n, double *out)
{
    if (n == 0) return;

    PB *arr = (PB *)xmalloc(n * sizeof(PB));
    for (size_t i = 0; i < n; i++) {
        arr[i].p = pvals[i];
        arr[i].idx = i;
    }

    qsort(arr, n, sizeof(PB), cmp_pb);

    /*
     * statsmodels implementation: sort p ascending, compute adjusted = p * n / rank,
     * then take the cumulative minimum from the end (keeps it monotonic).
     */
    double *adj = (double *)xmalloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        double rank = (double)(i + 1);
        adj[i] = arr[i].p * (double)n / rank;
        if (adj[i] > 1.0) adj[i] = 1.0;
    }

    for (size_t i = n - 1; i > 0; i--) {
        if (adj[i - 1] > adj[i]) adj[i - 1] = adj[i];
    }

    for (size_t i = 0; i < n; i++) {
        out[arr[i].idx] = adj[i];
    }

    free(arr);
    free(adj);
}
