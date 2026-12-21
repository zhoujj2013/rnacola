/*
 * stats.h -- statistical utilities: Fisher's exact test, Benjamini-Hochberg correction
 */

#ifndef RNACOLA_STATS_H
#define RNACOLA_STATS_H

#include <stddef.h>

typedef enum {
    ALT_GREATER = 0,   /* enrichment: odds_ratio > 1 side */
    ALT_LESS,
    ALT_TWO_SIDED
} FisherAlt;

/*
 * Fisher's exact test (2x2 contingency table).
 *
 *   table = [[a, b],
 *            [c, d]]
 *
 * rows = in community / outside community; columns = target gene / non-target.
 *
 * Returns the p-value; odds_ratio is returned through the pointer.
 * Matches scipy.stats.fisher_exact's definition:
 *   odds_ratio = (a * d) / (b * c)
 *   if the denominator is 0, return inf or 0 following scipy's convention.
 */
double fisher_exact(int a, int b, int c, int d,
                    FisherAlt alt, double *odds_ratio_out);

/*
 * Benjamini-Hochberg correction (same as statsmodels multipletests(method="fdr_bh")).
 *
 * pvals: input p-value array
 * n:     number of values
 * out:   output adjusted p-values (may alias the input array)
 */
void fdr_bh(const double *pvals, size_t n, double *out);

#endif /* RNACOLA_STATS_H */
