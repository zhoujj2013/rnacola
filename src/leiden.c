/*
 * leiden.c -- Leiden community detection (RBConfigurationVertexPartition)
 *
 * Algorithm structure (matches leidenalg's default flow):
 *   1. initialize with a singleton partition
 *   2. local moving: visit nodes in random order and move each to the adjacent community with the largest gain
 *   3. refinement: constrained local moving inside each community to obtain sub-communities
 *   4. if n_sub == n_comms, converged: stop
 *   5. otherwise aggregate by sub-community (contract to super-nodes, internal edges become self-loops) and go back to 2
 *
 * Quality function (RBConfiguration):
 *   Q = sum_c [ e_c/m - gamma * (K_c/(2m))^2 ]
 * where e_c is the sum of edge weights inside community c, K_c the sum of node degrees in it, m the total edge weight.
 *
 * Gain of moving node v from community A to B (multiplied by m):
 *   Delta = w(v,B) - w(v,A\{v}) + gamma * k_v * (K_A - K_B - k_v) / (2m)
 *
 * Note: leidenalg uses igraph's RNG while this uses a self-contained PCG32,
 * so partitions will not be bit-identical to the Python version, though statistically equivalent.
 */

#include "leiden.h"

#include "common.h"

#include <math.h>
#include <string.h>

/* ============================================================
 * Random numbers (PCG32)
 * ============================================================ */

typedef struct {
    uint64_t state;
    uint64_t inc;
} Rng;

static void rng_seed(Rng *r, uint64_t seed)
{
    r->state = 0;
    r->inc = (seed << 1u) | 1u;
    /* Discard the first few outputs to mix the state thoroughly */
    for (int i = 0; i < 4; i++) {
        uint64_t old = r->state;
        r->state = old * 6364136223846793005ULL + r->inc;
    }
}

static uint32_t rng_next(Rng *r)
{
    uint64_t old = r->state;
    r->state = old * 6364136223846793005ULL + r->inc;

    uint32_t xorshifted = (uint32_t)(((old >> 18u) ^ old) >> 27u);
    uint32_t rot = (uint32_t)(old >> 59u);
    return (xorshifted >> rot) | (xorshifted << ((-rot) & 31u));
}

/* Uniform random integer in [0, n) */
static uint32_t rng_below(Rng *r, uint32_t n)
{
    if (n <= 1) return 0;
    /* Rejection sampling to avoid modulo bias */
    uint32_t threshold = (uint32_t)(-n) % n;
    for (;;) {
        uint32_t x = rng_next(r);
        if (x >= threshold) return x % n;
    }
}

static void shuffle(int32_t *a, int32_t n, Rng *r)
{
    for (int32_t i = n - 1; i > 0; i--) {
        uint32_t j = rng_below(r, (uint32_t)(i + 1));
        int32_t tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
    }
}

/* ============================================================
 * Weighted graph (CSR adjacency + self-loops stored separately)
 * ============================================================ */

typedef struct {
    int32_t n;
    double *selfw;      /* self-loop weight; contributes 2*selfw to wdeg */
    double *wdeg;       /* weighted degree */
    int32_t *adj_start; /* n+1 */
    int32_t *adj;       /* neighbors */
    double *adjw;       /* edge weights */
    size_t n_edges;     /* number of non-self-loop edges (undirected, stored once) */
    double m2;          /* sum(wdeg) = 2m */
} WGraph;

static void wgraph_free(WGraph *g)
{
    if (!g) return;
    free(g->selfw);
    free(g->wdeg);
    free(g->adj_start);
    free(g->adj);
    free(g->adjw);
    free(g);
}

/* ---- Hash set used to deduplicate undirected edges ---- */

typedef struct {
    uint64_t *keys;
    size_t n;
    size_t cap;
    size_t slot_cap;
    size_t *slot;
} EdgeSet;

static void edgeset_init(EdgeSet *s)
{
    s->keys = NULL;
    s->n = 0;
    s->cap = 0;
    s->slot_cap = 1024;
    s->slot = (size_t *)xcalloc(s->slot_cap, sizeof(size_t));
}

static uint64_t edgeset_hash(uint64_t k)
{
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

/* Return 0 if key already exists; otherwise insert and return 1. */
static int edgeset_insert(EdgeSet *s, uint64_t key)
{
    if ((s->n + 1) * 2 > s->slot_cap) {
        size_t new_cap = s->slot_cap * 2;
        size_t *old = s->slot;
        size_t old_cap = s->slot_cap;

        s->slot = (size_t *)xcalloc(new_cap, sizeof(size_t));
        s->slot_cap = new_cap;

        for (size_t i = 0; i < old_cap; i++) {
            if (old[i] == 0) continue;
            size_t idx = old[i] - 1;
            size_t pos = (size_t)(edgeset_hash(s->keys[idx]) & (new_cap - 1));
            while (s->slot[pos] != 0) pos = (pos + 1) & (new_cap - 1);
            s->slot[pos] = idx + 1;
        }
        free(old);
    }

    size_t pos = (size_t)(edgeset_hash(key) & (s->slot_cap - 1));
    while (s->slot[pos] != 0) {
        size_t idx = s->slot[pos] - 1;
        if (s->keys[idx] == key) return 0;
        pos = (pos + 1) & (s->slot_cap - 1);
    }

    if (s->n == s->cap) {
        s->cap = s->cap ? s->cap * 2 : 256;
        s->keys = (uint64_t *)xrealloc(s->keys, s->cap * sizeof(uint64_t));
    }
    s->keys[s->n] = key;
    s->slot[pos] = s->n + 1;
    s->n++;
    return 1;
}

static void edgeset_free(EdgeSet *s)
{
    free(s->keys);
    free(s->slot);
}

/* ---- Build graph ---- */

/*
 * Build the graph from an undirected edge list. Two things are done:
 *   1. drop self-loops (a == b)
 *   2. deduplicate ((a,b) and (b,a) are the same edge)
 */
static WGraph *wgraph_from_edges(
    int32_t n,
    const int32_t *edges,
    size_t n_edges)
{
    WGraph *g = (WGraph *)xcalloc(1, sizeof(WGraph));
    g->n = n;
    g->selfw = (double *)xcalloc((size_t)(n ? n : 1), sizeof(double));
    g->wdeg = (double *)xcalloc((size_t)(n ? n : 1), sizeof(double));

    /* ---- Deduplicate ---- */

    EdgeSet seen;
    edgeset_init(&seen);

    size_t cap = n_edges ? n_edges : 1;
    int32_t *eu = (int32_t *)xmalloc(cap * sizeof(int32_t));
    int32_t *ev = (int32_t *)xmalloc(cap * sizeof(int32_t));
    size_t m = 0;

    for (size_t i = 0; i < n_edges; i++) {
        int32_t a = edges[i * 2];
        int32_t b = edges[i * 2 + 1];

        if (a == b) continue;
        if (a < 0 || b < 0 || a >= n || b >= n) continue;

        int32_t lo = a < b ? a : b;
        int32_t hi = a < b ? b : a;
        uint64_t key = ((uint64_t)(uint32_t)lo << 32) | (uint64_t)(uint32_t)hi;

        if (!edgeset_insert(&seen, key)) continue;

        eu[m] = lo;
        ev[m] = hi;
        m++;
    }

    edgeset_free(&seen);

    g->n_edges = m;

    /* ---- Build CSR ---- */

    int32_t *deg = (int32_t *)xcalloc((size_t)(n ? n : 1), sizeof(int32_t));
    for (size_t i = 0; i < m; i++) {
        deg[eu[i]]++;
        deg[ev[i]]++;
    }

    g->adj_start = (int32_t *)xmalloc((size_t)(n + 1) * sizeof(int32_t));
    g->adj_start[0] = 0;
    for (int32_t i = 0; i < n; i++) {
        g->adj_start[i + 1] = g->adj_start[i] + deg[i];
    }

    int32_t total = g->adj_start[n];
    g->adj = (int32_t *)xmalloc((size_t)(total ? total : 1) * sizeof(int32_t));
    g->adjw = (double *)xmalloc((size_t)(total ? total : 1) * sizeof(double));

    int32_t *fill = (int32_t *)xcalloc((size_t)(n ? n : 1), sizeof(int32_t));
    for (size_t i = 0; i < m; i++) {
        int32_t a = eu[i], b = ev[i];

        g->adj[g->adj_start[a] + fill[a]] = b;
        g->adjw[g->adj_start[a] + fill[a]] = 1.0;
        fill[a]++;

        g->adj[g->adj_start[b] + fill[b]] = a;
        g->adjw[g->adj_start[b] + fill[b]] = 1.0;
        fill[b]++;
    }

    /* ---- Degrees ---- */

    g->m2 = 0.0;
    for (int32_t i = 0; i < n; i++) {
        g->wdeg[i] = 2.0 * g->selfw[i] + (double)deg[i];
        g->m2 += g->wdeg[i];
    }

    free(deg);
    free(fill);
    free(eu);
    free(ev);

    return g;
}

/* ---- Aggregation ---- */

/*
 * Contract the graph by the refined partition: each sub-community becomes a node,
 * edges inside a sub-community become self-loops, edges across sub-communities become weighted edges.
 */
static WGraph *wgraph_aggregate(
    const WGraph *g,
    const int32_t *refined,
    int32_t n_new)
{
    WGraph *h = (WGraph *)xcalloc(1, sizeof(WGraph));
    h->n = n_new;
    h->selfw = (double *)xcalloc((size_t)(n_new ? n_new : 1), sizeof(double));
    h->wdeg = (double *)xcalloc((size_t)(n_new ? n_new : 1), sizeof(double));

    /* First count edges per new node (self-loops handled separately) */
    int32_t *deg = (int32_t *)xcalloc((size_t)(n_new ? n_new : 1), sizeof(int32_t));

    /* Self-loops: original self-loops + edges inside the same sub-community */
    for (int32_t v = 0; v < g->n; v++) {
        h->selfw[refined[v]] += g->selfw[v];
    }

    /* Iterate over all non-self-loop edges */
    for (int32_t v = 0; v < g->n; v++) {
        for (int32_t k = g->adj_start[v]; k < g->adj_start[v + 1]; k++) {
            int32_t u = g->adj[k];
            if (u < v) continue;   /* Process each edge only once */

            double w = g->adjw[k];
            int32_t cu = refined[u];
            int32_t cv = refined[v];

            if (cu == cv) {
                h->selfw[cu] += w;
            } else {
                deg[cu]++;
                deg[cv]++;
            }
        }
    }

    /* Build CSR */
    h->adj_start = (int32_t *)xmalloc((size_t)(n_new + 1) * sizeof(int32_t));
    h->adj_start[0] = 0;
    for (int32_t i = 0; i < n_new; i++) {
        h->adj_start[i + 1] = h->adj_start[i] + deg[i];
    }

    int32_t total = h->adj_start[n_new];
    h->adj = (int32_t *)xmalloc((size_t)(total ? total : 1) * sizeof(int32_t));
    h->adjw = (double *)xmalloc((size_t)(total ? total : 1) * sizeof(double));

    int32_t *fill = (int32_t *)xcalloc((size_t)(n_new ? n_new : 1), sizeof(int32_t));

    for (int32_t v = 0; v < g->n; v++) {
        for (int32_t k = g->adj_start[v]; k < g->adj_start[v + 1]; k++) {
            int32_t u = g->adj[k];
            if (u < v) continue;

            double w = g->adjw[k];
            int32_t cu = refined[u];
            int32_t cv = refined[v];

            if (cu == cv) continue;

            h->adj[h->adj_start[cu] + fill[cu]] = cv;
            h->adjw[h->adj_start[cu] + fill[cu]] = w;
            fill[cu]++;

            h->adj[h->adj_start[cv] + fill[cv]] = cu;
            h->adjw[h->adj_start[cv] + fill[cv]] = w;
            fill[cv]++;
        }
    }

    /* Edge count = total / 2 */
    h->n_edges = (size_t)total / 2;

    h->m2 = 0.0;
    for (int32_t i = 0; i < n_new; i++) {
        h->wdeg[i] = 2.0 * h->selfw[i] + (double)deg[i];
        h->m2 += h->wdeg[i];
    }

    free(deg);
    free(fill);

    return h;
}

/* ============================================================
 * local moving
 * ============================================================ */

#define MOVE_EPS 1e-12

/*
 * Whether a node may "become a new empty community".
 *
 * leidenalg's default consider_comms = ALL_NEIGH_COMMS only considers communities
 * of neighbors, not empty ones. An earlier C version also allowed empty communities, causing over-splitting
 * (too many communities, low modularity). Disabled by default here, matching leidenalg.
 */
static const int ALLOW_EMPTY_COMM = 0;

/*
 * Run local moving on the graph.
 *
 * If init_membership is non-NULL, start from that partition (used after aggregation);
 * otherwise start from the singleton partition.
 *
 * Returns the membership array (caller frees it); *n_comms_out is the community count.
 */
static int32_t *local_moving(
    const WGraph *g,
    double gamma,
    Rng *rng,
    const int32_t *init_membership,
    int32_t init_n_comms,
    int32_t *n_comms_out)
{
    int32_t n = g->n;
    if (n == 0) {
        *n_comms_out = 0;
        return NULL;
    }

    int32_t *membership = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));

    /*
     * Capacity of community-related arrays. Community ids never exceed n_comms-1;
     * when empty communities are allowed n_comms can grow up to 2n, so allocate 2n+1 uniformly,
     * avoiding out-of-bounds writes to K[best]/acc[B]/mark[B] (the earlier bug that distorted results).
     */
    size_t comm_cap = (size_t)(2 * n + 1);
    double *K = (double *)xcalloc(comm_cap, sizeof(double));   /* sum of degrees per community */
    int32_t n_comms;

    if (init_membership) {
        memcpy(membership, init_membership, (size_t)n * sizeof(int32_t));
        n_comms = init_n_comms;
        for (int32_t v = 0; v < n; v++) K[membership[v]] += g->wdeg[v];
    } else {
        for (int32_t v = 0; v < n; v++) {
            membership[v] = v;
            K[v] = g->wdeg[v];
        }
        n_comms = n;
    }

    /* Temporary table for accumulating neighbor community weights */
    double *acc = (double *)xcalloc(comm_cap, sizeof(double));
    int32_t *mark = (int32_t *)xcalloc(comm_cap, sizeof(int32_t));
    int32_t stamp = 0;

    int32_t *order = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));
    for (int32_t v = 0; v < n; v++) order[v] = v;

    double m2 = g->m2;

    int improved = 1;
    while (improved) {
        improved = 0;
        shuffle(order, n, rng);

        for (int32_t idx = 0; idx < n; idx++) {
            int32_t v = order[idx];

            int32_t A = membership[v];
            double kv = g->wdeg[v];
            double KA = K[A];

            /* Accumulate neighbor community weights, also computing w(v, A\{v}) */
            stamp++;
            double w_to_A = 0.0;
            int n_touched = 0;
            int32_t cap = g->adj_start[v + 1] - g->adj_start[v];
            int32_t *touched = (int32_t *)xmalloc((size_t)(cap + 1) * sizeof(int32_t));

            for (int32_t k = g->adj_start[v]; k < g->adj_start[v + 1]; k++) {
                int32_t u = g->adj[k];
                double w = g->adjw[k];
                int32_t B = membership[u];

                if (B == A) {
                    w_to_A += w;
                    continue;
                }

                if (mark[B] != stamp) {
                    mark[B] = stamp;
                    acc[B] = 0.0;
                    touched[n_touched++] = B;
                }
                acc[B] += w;
            }

            /* ---- Find the target with the largest gain ---- */

            double best_gain = MOVE_EPS;
            int32_t best = A;

            /* Existing adjacent communities */
            for (int t = 0; t < n_touched; t++) {
                int32_t B = touched[t];
                double gain = acc[B] - w_to_A
                            + gamma * kv * (KA - K[B] - kv) / m2;
                if (gain > best_gain) {
                    best_gain = gain;
                    best = B;
                }
            }

            /* New empty community (disabled by default, aligned with leidenalg ALL_NEIGH_COMMS) */
            if (ALLOW_EMPTY_COMM) {
                double gain_empty = -w_to_A + gamma * kv * (KA - kv) / m2;
                if (gain_empty > best_gain) {
                    best_gain = gain_empty;
                    best = n_comms;   /* new community id */
                }
            }

            free(touched);

            /* ---- Perform the move ---- */

            if (best != A) {
                if (best == n_comms) {
                    K[best] = 0.0;
                    n_comms++;
                }
                K[A] -= kv;
                K[best] += kv;
                membership[v] = best;
                improved = 1;
            }
        }
    }

    /* ---- Compress community ids to 0..n_comms-1 ---- */

    int32_t *remap = (int32_t *)xmalloc((size_t)n_comms * sizeof(int32_t));
    for (int32_t c = 0; c < n_comms; c++) remap[c] = -1;

    int32_t next = 0;
    for (int32_t v = 0; v < n; v++) {
        int32_t c = membership[v];
        if (remap[c] < 0) remap[c] = next++;
        membership[v] = remap[c];
    }

    free(remap);
    free(acc);
    free(mark);
    free(order);
    free(K);

    *n_comms_out = next;
    return membership;
}

/* ============================================================
 * refinement
 * ============================================================ */

/*
 * Leiden refinement (Traag et al. 2019, section 3.2).
 *
 * Key point: this is NOT another modularity-gain-driven local moving,
 * but purely random merging plus a connectivity criterion:
 *
 *   1. within each community, first make each node its own singleton sub-community;
 *   2. visit nodes v in random order: if v is still a singleton sub-community, among adjacent sub-communities
 *      in the SAME parent community find those "well connected" to v (all members of that sub-community are neighbors of v),
 *      and merge with a randomly picked one;
 *   3. merging only ever grows, so refined is always a refinement of partition.
 *
 * Why it must be written this way:
 *   an earlier version implemented refinement as "gain-based local moving restricted to the parent community".
 *   When partition is already a local gain optimum, that reproduces partition unchanged,
 *   so n_ref == n_comms immediately triggers convergence and aggregation never happens --
 *   equivalent to a single-layer Louvain-style local moving, with noticeably low modularity.
 *   As in the paper, refinement usually cuts more, smaller pieces than the community count,
 *   so aggregation is meaningful and the next local moving can rearrange at the community-block level.
 *
 * Returns the refined array (caller frees it); *n_ref_out is the sub-community count.
 */
static int32_t *refine(
    const WGraph *g,
    const int32_t *partition,
    Rng *rng,
    int32_t *n_ref_out)
{
    int32_t n = g->n;
    if (n == 0) {
        *n_ref_out = 0;
        return NULL;
    }

    int32_t *refined = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));
    int32_t *sz = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));   /* sub-community size */
    int32_t *head = (int32_t *)xmalloc((size_t)n * sizeof(int32_t)); /* member list head */
    int32_t *nxt = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));  /* member list next */

    for (int32_t v = 0; v < n; v++) {
        refined[v] = v;   /* singleton */
        sz[v] = 1;
        head[v] = v;
        nxt[v] = -1;
    }

    /*
     * Two independent marker tables; they must not be shared:
     *   is_nb[]      -- records "who is a neighbor of v" (criterion S subset of N(v))
     *   considered[] -- records "which sub-communities were considered this round" (avoid re-adding)
     * An earlier version shared one table, so a candidate sub-community's own mark was overwritten,
     * connectivity checks always failed, refinement never cut anything and aggregation never happened.
     */
    int32_t *is_nb = (int32_t *)xcalloc((size_t)n, sizeof(int32_t));
    int32_t *considered = (int32_t *)xcalloc((size_t)n, sizeof(int32_t));
    int32_t nb_stamp = 0;
    int32_t cand_stamp = 0;

    int32_t *order = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));
    for (int32_t v = 0; v < n; v++) order[v] = v;
    shuffle(order, n, rng);

    int32_t *cand = NULL;
    int32_t cand_cap = 0;

    for (int32_t idx = 0; idx < n; idx++) {
        int32_t v = order[idx];

        /* Only handle sub-communities that are still singletons (skip nodes already merged away) */
        if (refined[v] != v || sz[v] != 1) continue;

        int32_t pv = partition[v];

        /* Mark the neighbors of v */
        nb_stamp++;
        for (int32_t k = g->adj_start[v]; k < g->adj_start[v + 1]; k++) {
            is_nb[g->adj[k]] = nb_stamp;
        }

        /* Collect candidate sub-communities in the same parent community that are well connected */
        cand_stamp++;
        int32_t n_cand = 0;

        for (int32_t k = g->adj_start[v]; k < g->adj_start[v + 1]; k++) {
            int32_t u = g->adj[k];
            if (partition[u] != pv) continue;   /* do not cross parent communities */

            int32_t c = refined[u];
            if (c == v) continue;               /* itself */
            if (sz[c] == 0) continue;           /* empty shell already merged away */

            if (considered[c] == cand_stamp) continue;   /* already considered */
            considered[c] = cand_stamp;

            /*
             * Well-connected criterion: all members of sub-community c must be neighbors of v.
             * (In the Leiden paper: S subset of N(v))
             */
            int well = 1;
            for (int32_t m = head[c]; m >= 0; m = nxt[m]) {
                if (is_nb[m] != nb_stamp) { well = 0; break; }
            }
            if (!well) continue;

            if (n_cand == cand_cap) {
                cand_cap = cand_cap ? cand_cap * 2 : 16;
                cand = (int32_t *)xrealloc(cand, (size_t)cand_cap * sizeof(int32_t));
            }
            cand[n_cand++] = c;
        }

        if (n_cand == 0) continue;   /* stay a singleton */

        /* Randomly pick one candidate and merge */
        int32_t pick = cand[rng_below(rng, (uint32_t)n_cand)];

        /* Merge v into pick */
        refined[v] = pick;
        nxt[v] = head[pick];
        head[pick] = v;
        sz[pick] += 1;
        sz[v] = 0;
    }

    /* ---- Compress sub-community ids to 0..n_ref-1 ---- */

    int32_t *remap = (int32_t *)xmalloc((size_t)n * sizeof(int32_t));
    for (int32_t c = 0; c < n; c++) remap[c] = -1;

    int32_t next = 0;
    for (int32_t v = 0; v < n; v++) {
        int32_t c = refined[v];
        if (remap[c] < 0) remap[c] = next++;
        refined[v] = remap[c];
    }

    free(remap);
    free(is_nb);
    free(considered);
    free(order);
    free(sz);
    free(head);
    free(nxt);
    free(cand);

    *n_ref_out = next;
    return refined;
}

/* ============================================================
 * Quality evaluation (for debugging)
 * ============================================================ */

/*
 * Compute RBConfiguration modularity Q on the original edge set:
 *   Q = sum_c [ e_c/(2m) - gamma*(K_c/(2m))^2 ]
 * where e_c is the sum of edge weights inside community c (each edge counted once), K_c the sum of degrees in it.
 */
static double modularity_of(
    int32_t n,
    const int32_t *edges,
    size_t n_edges,
    const int32_t *membership,
    double gamma)
{
    if (n <= 0 || n_edges == 0) return 0.0;

    double *deg = (double *)xcalloc((size_t)n, sizeof(double));
    double m2 = 0.0;

    /* Undirected graph: each edge contributes 1 to both endpoints */
    for (size_t i = 0; i < n_edges; i++) {
        int32_t a = edges[i * 2], b = edges[i * 2 + 1];
        if (a == b || a < 0 || b < 0 || a >= n || b >= n) continue;
        deg[a] += 1.0;
        deg[b] += 1.0;
        m2 += 2.0;
    }
    if (m2 <= 0) { free(deg); return 0.0; }

    /* Internal edge weight and degree sum of each community */
    double *e_in = (double *)xcalloc((size_t)n, sizeof(double));
    double *K = (double *)xcalloc((size_t)n, sizeof(double));

    for (size_t i = 0; i < n_edges; i++) {
        int32_t a = edges[i * 2], b = edges[i * 2 + 1];
        if (a == b || a < 0 || b < 0 || a >= n || b >= n) continue;
        if (membership[a] == membership[b]) e_in[membership[a]] += 1.0;
    }
    for (int32_t v = 0; v < n; v++) K[membership[v]] += deg[v];

    double q = 0.0;
    for (int32_t c = 0; c < n; c++) {
        double frac = K[c] / m2;
        /* e_in is the internal edge weight sum of a community (each edge once), matching 2*e_c/m2 in Q */
        q += 2.0 * e_in[c] / m2 - gamma * frac * frac;
    }

    free(deg);
    free(e_in);
    free(K);
    return q;
}

/* ============================================================
 * Main entry point
 * ============================================================ */

LeidenResult leiden_partition(
    int32_t n_nodes,
    const int32_t *edges,
    size_t n_edges,
    double resolution,
    uint64_t seed)
{
    LeidenResult res;
    res.membership = NULL;
    res.n_communities = 0;

    if (n_nodes <= 0) return res;

    Rng rng;
    rng_seed(&rng, seed);

    WGraph *g = wgraph_from_edges(n_nodes, edges, n_edges);

    /* original node -> current aggregated graph node */
    int32_t *orig2node = (int32_t *)xmalloc((size_t)n_nodes * sizeof(int32_t));
    for (int32_t i = 0; i < n_nodes; i++) orig2node[i] = i;

    /* aggregated graph node -> one representative original node */
    int32_t *agg2orig = (int32_t *)xmalloc((size_t)n_nodes * sizeof(int32_t));
    for (int32_t i = 0; i < n_nodes; i++) agg2orig[i] = i;

    int32_t n_comms = 0;
    int32_t *partition = local_moving(g, resolution, &rng, NULL, 0, &n_comms);

    if (getenv("LEIDEN_DEBUG")) {
        fprintf(stderr, "[leiden] round 0: n=%d m2=%.1f comms=%d\n",
                g->n, g->m2, n_comms);
    }

    int round = 0;
    for (;;) {
        /* Aggregated graph size never increases; iteration cap is just a safety valve */
        if (round > 100) {
            if (getenv("LEIDEN_DEBUG"))
                fprintf(stderr, "[leiden] hit the 100-iteration cap and stopped early\n");
            break;
        }

        int32_t n_ref = 0;
        int32_t *refined = refine(g, partition, &rng, &n_ref);

        if (getenv("LEIDEN_DEBUG")) {
            fprintf(stderr, "[leiden] round %d: n=%d comms=%d refined=%d\n",
                    ++round, g->n, n_comms, n_ref);
        } else {
            round++;
        }

        /*
         * Convergence condition: refinement did not split anything (refined matches partition one-to-one).
         * Note n_ref is always >= n_comms (refined refines partition),
         * so an equality test suffices.
         */
        if (n_ref == n_comms) {
            free(refined);
            break;
        }

        /* ---- Aggregate by refined ---- */

        WGraph *g2 = wgraph_aggregate(g, refined, n_ref);

        /* Map original nodes to the new graph */
        for (int32_t i = 0; i < n_nodes; i++) {
            orig2node[i] = refined[orig2node[i]];
        }

        /* Pick one original representative per node of the new graph (for records/debugging only) */
        int32_t *agg2orig_new = (int32_t *)xmalloc((size_t)n_ref * sizeof(int32_t));
        for (int32_t c = 0; c < n_ref; c++) agg2orig_new[c] = -1;
        for (int32_t v = 0; v < g->n; v++) {
            int32_t c = refined[v];
            if (agg2orig_new[c] < 0) agg2orig_new[c] = agg2orig[v];
        }

        /*
         * Map the partition to the aggregated graph.
         * Note: partition indexes "nodes of the previous graph" (0..g->n-1),
         * while agg2orig holds original node numbers; the two must not be mixed.
         * Refinement is confined to the same parent community, so all members of one sub-community
         * share the same partition value; write directly by old graph node.
         */
        int32_t *partition2 = (int32_t *)xmalloc((size_t)n_ref * sizeof(int32_t));
        for (int32_t c = 0; c < n_ref; c++) partition2[c] = 0;
        for (int32_t v = 0; v < g->n; v++) {
            partition2[refined[v]] = partition[v];
        }

        /* Count actual communities in partition2 and renumber them to 0..n_comms2-1 */
        int32_t *remap2 = (int32_t *)xmalloc((size_t)n_ref * sizeof(int32_t));
        for (int32_t c = 0; c < n_ref; c++) remap2[c] = -1;

        int32_t n_comms2 = 0;
        for (int32_t c = 0; c < n_ref; c++) {
            int32_t old = partition2[c];
            if (remap2[old] < 0) remap2[old] = n_comms2++;
            partition2[c] = remap2[old];
        }
        free(remap2);

        free(refined);
        free(agg2orig);
        agg2orig = agg2orig_new;

        wgraph_free(g);
        g = g2;

        free(partition);

        /* Continue local moving on the aggregated graph (from the mapped partition) */
        partition = local_moving(g, resolution, &rng, partition2, n_comms2, &n_comms);
        free(partition2);
    }

    /* ---- Map back to original nodes ---- */

    int32_t *final = (int32_t *)xmalloc((size_t)n_nodes * sizeof(int32_t));
    for (int32_t i = 0; i < n_nodes; i++) {
        final[i] = partition[orig2node[i]];
    }

    /* ---- Compress to 0..n-1 ---- */

    int32_t *remap = (int32_t *)xmalloc((size_t)(n_comms ? n_comms : 1) * sizeof(int32_t));
    for (int32_t c = 0; c < n_comms; c++) remap[c] = -1;

    int32_t next = 0;
    for (int32_t i = 0; i < n_nodes; i++) {
        int32_t c = final[i];
        if (remap[c] < 0) remap[c] = next++;
        final[i] = remap[c];
    }

    free(remap);
    free(partition);
    free(orig2node);
    free(agg2orig);
    wgraph_free(g);

    res.membership = final;
    res.n_communities = next;

    if (getenv("LEIDEN_DEBUG")) {
        fprintf(stderr, "[leiden] final: comms=%d Q=%.6f\n",
                next, modularity_of(n_nodes, edges, n_edges, final, resolution));
        for (int32_t i = 0; i < n_nodes; i++) fprintf(stderr, " %d", final[i]);
        fprintf(stderr, "\n");
    }

    return res;
}

void leiden_result_free(LeidenResult *r)
{
    if (!r) return;
    free(r->membership);
    r->membership = NULL;
    r->n_communities = 0;
}
