/*
 * leiden.h -- Leiden community detection (RBConfigurationVertexPartition)
 *
 * Replicates the behavior of leidenalg.find_partition(..., RBConfigurationVertexPartition,
 * resolution_parameter=gamma, seed=seed):
 *
 *   RBConfiguration quality function (CPM variant with configuration-model null model):
 *     Q = sum_c [ e_c - gamma * (K_c^2) / (4m) ]
 *   where e_c is the number of edges inside community c (each edge counted once),
 *   K_c is the sum of degrees of nodes in the community, and m is the total edge count.
 *
 *   leidenalg's default flow:
 *     1. start with each node in its own community
 *     2. repeat local moving until quality stops improving
 *     3. refinement (local moving inside communities, constrained by gamma)
 *     4. aggregation (contract each refined sub-community into a super-node)
 *     5. go back to 2 until quality stops improving after aggregation
 *
 *   Randomness: leidenalg uses igraph's RNG. A reproducible self-contained PCG64
 *   is used here instead, so **results will not be bit-identical to the Python
 *   version**, but statistical properties match. For strict alignment, run the
 *   partition once in Python and export membership for the C version to use.
 */

#ifndef RNACOLA_LEIDEN_H
#define RNACOLA_LEIDEN_H

#include <stdint.h>
#include <stddef.h>

typedef struct {
    int32_t *membership;  /* community id of each original node */
    int32_t n_communities;
} LeidenResult;

/*
 * Run Leiden partitioning on an undirected graph.
 *
 * Parameters:
 *   n_nodes      number of nodes
 *   edges        edge array, length 2 * n_edges; each edge stores two endpoints (0-based)
 *   n_edges      number of edges
 *   resolution   gamma parameter
 *   seed         random seed
 *
 * Returns: membership array (caller must free) and the number of communities.
 *          Isolated nodes each become their own community.
 */
LeidenResult leiden_partition(
    int32_t n_nodes,
    const int32_t *edges,
    size_t n_edges,
    double resolution,
    uint64_t seed
);

void leiden_result_free(LeidenResult *r);

#endif /* RNACOLA_LEIDEN_H */
