/*
 * community.c -- read clscore results, build the colocalization network, run Leiden clustering
 *
 * Mirrors the Python `rnacola community`. Output matches the Python version:
 *   outdir/communities.tsv          two columns: community, gene (sorted by community, gene)
 *   outdir/community_summary.tsv    three columns: community, n_genes, n_edges
 *   outdir/community/community_<id>.txt   induced-subgraph edge list of each community
 *
 * Contains no plotting logic.
 */

#include "community.h"

#include "common.h"
#include "leiden.h"

#include <ctype.h>
#include <sys/stat.h>

/* Columns that the clscore result must contain */
static const char *CLSCORE_REQUIRED[] = {
    "observe_gene", "reference_gene", "p_value", "min_p_value",
    "effect_area", "last_intersection", "max_enrichment",
    "max_z_score", "max_enrichment_radius", "max_z_radius", NULL
};

/* ---- Parse header, return the index of each required column; -1 if missing, with an error message ---- */

static int locate_columns(char **header, int n_header, int *idx, char *err, size_t err_cap)
{
    for (int r = 0; CLSCORE_REQUIRED[r]; r++) {
        idx[r] = -1;
        for (int i = 0; i < n_header; i++) {
            if (!strcmp(header[i], CLSCORE_REQUIRED[r])) {
                idx[r] = i;
                break;
            }
        }
        if (idx[r] < 0) {
            snprintf(err, err_cap, "missing required columns: %s", CLSCORE_REQUIRED[r]);
            return 0;
        }
    }
    return 1;
}

/* Parse a float field; empty / "None" / "nan" returns NAN. */
static double parse_double(const char *s)
{
    if (!s || !*s) return NAN;
    if (!strcmp(s, "None") || !strcmp(s, "nan") || !strcmp(s, "NaN")) return NAN;

    char *end = NULL;
    double v = strtod(s, &end);
    if (end == s) return NAN;
    return v;
}

/* ============================================================
 * Edge set (for induced-subgraph stats and output)
 * ============================================================ */

typedef struct {
    int32_t a, b;
} EdgePair;

typedef struct {
    EdgePair *edges;
    size_t n;
    size_t cap;
} EdgeList;

static void edgelist_init(EdgeList *e)
{
    e->edges = NULL;
    e->n = 0;
    e->cap = 0;
}

static void edgelist_push(EdgeList *e, int32_t a, int32_t b)
{
    if (e->n == e->cap) {
        e->cap = e->cap ? e->cap * 2 : 1024;
        e->edges = (EdgePair *)xrealloc(e->edges, e->cap * sizeof(EdgePair));
    }
    e->edges[e->n].a = a;
    e->edges[e->n].b = b;
    e->n++;
}

static void edgelist_free(EdgeList *e)
{
    free(e->edges);
    e->edges = NULL;
    e->n = e->cap = 0;
}

/* ---- Comparison functions ---- */

static int cmp_str(const void *a, const void *b)
{
    const char *x = *(const char *const *)a;
    const char *y = *(const char *const *)b;
    return strcmp(x, y);
}

/* ============================================================
 * Main entry point
 * ============================================================ */

int cmd_community(int argc, char **argv)
{
    const char *input = NULL;
    const char *outdir = NULL;
    double pval_threshold = 0.05;
    double resolution = 1.0;
    uint64_t seed = 42;
    int min_community_size = 1;

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-i") || !strcmp(a, "--input") || !strcmp(a, "--clscore")) {
            if (++i >= argc) die("--input requires a path");
            input = argv[i];
        } else if (!strcmp(a, "-o") || !strcmp(a, "--outdir")) {
            if (++i >= argc) die("--outdir requires a path");
            outdir = argv[i];
        } else if (!strcmp(a, "--pval-threshold")) {
            if (++i >= argc) die("--pval-threshold requires a number");
            pval_threshold = atof(argv[i]);
        } else if (!strcmp(a, "--resolution")) {
            if (++i >= argc) die("--resolution requires a number");
            resolution = atof(argv[i]);
        } else if (!strcmp(a, "--random-seed")) {
            if (++i >= argc) die("--random-seed requires a number");
            seed = strtoull(argv[i], NULL, 10);
        } else if (!strcmp(a, "--min-community-size")) {
            if (++i >= argc) die("--min-community-size requires a number");
            min_community_size = atoi(argv[i]);
        } else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            printf(
                "Usage: rnacola-c community -i CLSCORE.tsv -o OUTDIR [options]\n"
                "  --pval-threshold F      p-value cutoff for graph edges (default 0.05)\n"
                "  --resolution F          Leiden resolution (default 1.0)\n"
                "  --random-seed N         random seed (default 42)\n"
                "  --min-community-size N  drop communities smaller than N (default 1)\n"
            );
            return 0;
        } else {
            fprintf(stderr, "unknown option: %s\n", a);
            return 2;
        }
    }

    if (!input || !outdir) die("missing -i and -o");

    if (!(pval_threshold > 0 && pval_threshold <= 1)) {
        die("--pval-threshold must be within (0, 1]");
    }
    if (resolution <= 0) die("--resolution must be positive");

    mkdir_p(outdir);

    /* ---- Read clscore result, build gene -> id map and edge list ---- */

    FILE *f = fopen(input, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: cannot open %s\n", input);
        return 2;
    }

    char *line = NULL;
    size_t cap = 0;

    if (!read_line(f, &line, &cap)) {
        fprintf(stderr, "ERROR: file is empty: %s\n", input);
        fclose(f);
        free(line);
        return 2;
    }

    strip_bom(line);

    int max_fields = 32;
    char **header = (char **)xcalloc((size_t)max_fields, sizeof(char *));
    int n_header = split_delim(line, header, max_fields, '\t');

    int idx[16];
    char err[256];
    if (!locate_columns(header, n_header, idx, err, sizeof(err))) {
        fprintf(stderr, "ERROR: %s\n", err);
        fclose(f);
        free(header);
        free(line);
        return 2;
    }

    StrMap genes;
    strmap_init(&genes);

    EdgeList all_edges;
    edgelist_init(&all_edges);

    long rows = 0;
    long skipped_self = 0;
    long skipped_nan = 0;
    long skipped_pval = 0;

    while (read_line(f, &line, &cap)) {
        char *fields[32];
        int nf = split_delim(line, fields, 32, '\t');
        if (nf == 0) continue;

        rows++;

        char *obs = trim(fields[idx[0]]);
        char *ref = trim(fields[idx[1]]);
        if (!*obs || !*ref) continue;

        double p = parse_double(fields[idx[2]]);
        if (!isfinite(p)) { skipped_nan++; continue; }
        if (p >= pval_threshold) { skipped_pval++; continue; }
        if (!strcmp(obs, ref)) { skipped_self++; continue; }

        size_t a = strmap_get_or_add(&genes, obs);
        size_t b = strmap_get_or_add(&genes, ref);

        edgelist_push(&all_edges, (int32_t)a, (int32_t)b);
    }

    fclose(f);
    free(line);
    free(header);

    int32_t n_genes = (int32_t)genes.n;

    fprintf(stderr,
        "[community] read %ld rows; kept %zu edges; skipped self_loop=%ld non_finite_p=%ld above_threshold=%ld\n",
        rows, all_edges.n, skipped_self, skipped_nan, skipped_pval);
    fprintf(stderr, "[community] network nodes: %d\n", n_genes);

    if (n_genes == 0 || all_edges.n == 0) {
        fprintf(stderr,
            "ERROR: no community was detected: check the p_value column of the clscore result,"
            " or relax --pval-threshold.\n");
        edgelist_free(&all_edges);
        strmap_free(&genes);
        return 1;
    }

    /* ---- Convert edge array to the flat format Leiden expects ---- */

    int32_t *flat = (int32_t *)xmalloc(all_edges.n * 2 * sizeof(int32_t));
    for (size_t i = 0; i < all_edges.n; i++) {
        flat[i * 2] = all_edges.edges[i].a;
        flat[i * 2 + 1] = all_edges.edges[i].b;
    }

    fprintf(stderr,
        "[community] running Leiden (resolution=%.3f, seed=%llu)...\n",
        resolution, (unsigned long long)seed);

    LeidenResult lr = leiden_partition(n_genes, flat, all_edges.n, resolution, seed);
    free(flat);

    fprintf(stderr, "[community] detected %d communities\n", lr.n_communities);

    /* ---- Count the gene list of each community ---- */

    int32_t *counts = (int32_t *)xcalloc((size_t)(lr.n_communities ? lr.n_communities : 1),
                                        sizeof(int32_t));
    for (int32_t i = 0; i < n_genes; i++) counts[lr.membership[i]]++;

    /* Drop communities that are too small */
    int32_t *keep = (int32_t *)xcalloc((size_t)(lr.n_communities ? lr.n_communities : 1),
                                       sizeof(int32_t));
    int32_t n_kept = 0;
    for (int32_t c = 0; c < lr.n_communities; c++) {
        if (counts[c] >= min_community_size) {
            keep[c] = n_kept++;
        } else {
            keep[c] = -1;
        }
    }

    if (n_kept == 0) {
        fprintf(stderr,
            "ERROR: every community is smaller than --min-community-size=%d; nothing to write.\n",
            min_community_size);
        free(counts);
        free(keep);
        leiden_result_free(&lr);
        edgelist_free(&all_edges);
        strmap_free(&genes);
        return 1;
    }

    /* ---- communities.tsv ---- */

    char path[4096];
    snprintf(path, sizeof(path), "%s/communities.tsv", outdir);

    FILE *out = fopen(path, "wb");
    if (!out) {
        fprintf(stderr, "ERROR: cannot write %s\n", path);
        free(counts);
        free(keep);
        leiden_result_free(&lr);
        edgelist_free(&all_edges);
        strmap_free(&genes);
        return 2;
    }

    fputs("community\tgene\n", out);

    /*
     * Output sorted by community, gene. To avoid storing a separate record table,
     * process community by community: collect its gene names, sort, then write.
     */
    char **bucket = (char **)xmalloc((size_t)(n_genes ? n_genes : 1) * sizeof(char *));

    long total_genes_out = 0;
    for (int32_t c = 0; c < lr.n_communities; c++) {
        if (keep[c] < 0) continue;

        int32_t nb = 0;
        for (int32_t i = 0; i < n_genes; i++) {
            if (lr.membership[i] == c) bucket[nb++] = genes.names[i];
        }

        qsort(bucket, (size_t)nb, sizeof(char *), cmp_str);

        for (int32_t i = 0; i < nb; i++) {
            fprintf(out, "%d\t%s\n", keep[c], bucket[i]);
        }
        total_genes_out += nb;
    }

    fclose(out);
    free(bucket);

    fprintf(stderr,
        "[community] wrote %s (%d communities, %ld genes)\n",
        path, n_kept, total_genes_out);

    /* ---- community_summary.tsv ---- */

    snprintf(path, sizeof(path), "%s/community_summary.tsv", outdir);
    out = fopen(path, "wb");
    if (!out) {
        fprintf(stderr, "ERROR: cannot write %s\n", path);
        free(counts);
        free(keep);
        leiden_result_free(&lr);
        edgelist_free(&all_edges);
        strmap_free(&genes);
        return 2;
    }

    fputs("community\tn_genes\tn_edges\n", out);

    /* ---- community/ directory ---- */

    char cdir[4096];
    snprintf(cdir, sizeof(cdir), "%s/community", outdir);
    mkdir_p(cdir);

    for (int32_t c = 0; c < lr.n_communities; c++) {
        if (keep[c] < 0) continue;

        /* Collect members of this community to test whether an edge falls inside it */
        int32_t nb = 0;
        for (int32_t i = 0; i < n_genes; i++) {
            if (lr.membership[i] == c) nb++;
        }

        /* Count induced-subgraph edges and collect them */
        EdgeList sub;
        edgelist_init(&sub);

        for (size_t e = 0; e < all_edges.n; e++) {
            int32_t a = all_edges.edges[e].a;
            int32_t b = all_edges.edges[e].b;
            if (lr.membership[a] == c && lr.membership[b] == c) {
                edgelist_push(&sub, a, b);
            }
        }

        fprintf(out, "%d\t%d\t%zu\n", keep[c], nb, sub.n);

        /* Write the edge table */
        char epath[8192];
        snprintf(epath, sizeof(epath), "%s/community_%d.txt", cdir, keep[c]);

        FILE *ef = fopen(epath, "wb");
        if (ef) {
            fputs("source\ttarget\n", ef);
            for (size_t e = 0; e < sub.n; e++) {
                fprintf(ef, "%s\t%s\n",
                        genes.names[sub.edges[e].a],
                        genes.names[sub.edges[e].b]);
            }
            fclose(ef);
        }

        edgelist_free(&sub);
    }

    fclose(out);
    fprintf(stderr, "[community] wrote %s\n", path);
    fprintf(stderr, "[community] community edge-list directory: %s\n", cdir);

    /* ---- Cleanup ---- */

    free(counts);
    free(keep);
    leiden_result_free(&lr);
    edgelist_free(&all_edges);
    strmap_free(&genes);

    return 0;
}
