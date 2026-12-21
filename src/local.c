/*
 * local.c -- Fisher enrichment of communities x subcellular regions
 *
 * Mirrors the Python `rnacola local-annotate`. Writes tables only, no heatmap.
 *
 * Input:
 *   - communities.tsv (two columns: community, gene)
 *   - localization table (gene column + several region columns; value 1 means belongs to that region)
 *
 * Output:
 *   - outdir/local_enrichment.tsv
 *     columns: community region comm_size target_in_comm target_fraction
 *         expected_target enrichment odds_ratio p_value p_adjusted enriched
 *     sorted by community, region (same as the Python version)
 *
 * Statistical definitions match the Python version:
 *   - background = union of all community genes
 *   - target genes = intersection of region marker genes and background
 *   - 2x2 table: a = in community and target; b = in community non-target;
 *                c = outside community and target; d = outside community non-target
 *   - Fisher exact test (default greater)
 *   - p-values adjusted with fdr_bh
 *   - enriched = p_adjusted < 0.05 and odds_ratio > 1
 */

#include "local.h"

#include "common.h"
#include "stats.h"

#include <ctype.h>
#include <sys/stat.h>

/* Metadata columns of the localization table that are not treated as regions (same as Python version) */
static const char *GENE_LOC_METADATA[] = {
    "gene", "gene_id", "gene_name", "symbol", "gene_symbol",
    "types", "count", "evidence_source", NULL
};

static int is_metadata_column(const char *name)
{
    for (int i = 0; GENE_LOC_METADATA[i]; i++) {
        if (!strcmp(name, GENE_LOC_METADATA[i])) return 1;
    }
    return 0;
}

/* Roughly check whether a string looks like ENSG00000123456(.N) */
static int looks_like_ensg(const char *s)
{
    if (!s || strncmp(s, "ENSG", 4) != 0) return 0;
    int digits = 0;
    const char *p = s + 4;
    while (*p >= '0' && *p <= '9') { digits++; p++; }
    if (digits < 11) return 0;
    if (*p == '\0') return 1;
    if (*p != '.') return 0;
    p++;
    while (*p >= '0' && *p <= '9') p++;
    return *p == '\0';
}

static int cmp_i32(const void *x, const void *y)
{
    int32_t a = *(const int32_t *)x;
    int32_t b = *(const int32_t *)y;
    return (a < b) ? -1 : (a > b ? 1 : 0);
}

/* ============================================================
 * Community reading
 * ============================================================ */

typedef struct {
    int32_t community;
    char *gene;
} CommGene;

typedef struct {
    CommGene *items;
    size_t n;
    size_t cap;
} CommList;

static void commlist_init(CommList *c)
{
    c->items = NULL;
    c->n = 0;
    c->cap = 0;
}

static void commlist_push(CommList *c, int32_t community, const char *gene)
{
    if (c->n == c->cap) {
        c->cap = c->cap ? c->cap * 2 : 1024;
        c->items = (CommGene *)xrealloc(c->items, c->cap * sizeof(CommGene));
    }
    c->items[c->n].community = community;
    c->items[c->n].gene = xstrdup(gene);
    c->n++;
}

static void commlist_free(CommList *c)
{
    for (size_t i = 0; i < c->n; i++) free(c->items[i].gene);
    free(c->items);
    c->items = NULL;
    c->n = c->cap = 0;
}

/* Read communities.tsv; requires the community / gene columns. */
static int read_communities(const char *path, CommList *out)
{
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: communities file does not exist: %s\n", path);
        return 0;
    }

    char *line = NULL;
    size_t cap = 0;

    if (!read_line(f, &line, &cap)) {
        fprintf(stderr, "ERROR: communities file is empty: %s\n", path);
        fclose(f);
        free(line);
        return 0;
    }

    strip_bom(line);

    char *header[8];
    int nh = split_delim(line, header, 8, '\t');

    int ci = -1, gi = -1;
    for (int i = 0; i < nh; i++) {
        if (!strcmp(header[i], "community")) ci = i;
        if (!strcmp(header[i], "gene")) gi = i;
    }

    if (ci < 0 || gi < 0) {
        fprintf(stderr,
            "ERROR: communities file is missing the community / gene columns; actual header: ");
        for (int i = 0; i < nh; i++) fprintf(stderr, "%s%s", i ? "\t" : "", header[i]);
        fprintf(stderr, "\n");
        fclose(f);
        free(line);
        return 0;
    }

    while (read_line(f, &line, &cap)) {
        char *fields[8];
        int nf = split_delim(line, fields, 8, '\t');
        if (nf <= ci || nf <= gi) continue;

        char *cid = trim(fields[ci]);
        char *gene = trim(fields[gi]);
        if (!*cid || !*gene) continue;

        commlist_push(out, atoi(cid), gene);
    }

    fclose(f);
    free(line);
    return 1;
}

/* ============================================================
 * Result rows
 * ============================================================ */

typedef struct {
    int32_t community;
    int region_idx;
    int comm_size;
    int target_in_comm;
    double target_fraction;
    double expected_target;
    double enrichment;
    double odds_ratio;
    double p_value;
    double p_adjusted;
    int enriched;
} Row;

/*
 * Sort criterion: same as the Python CLI.
 *
 * Python cmd_local_annotate ends with
 *   table.sort_values(["community", "region"], kind="mergesort")
 * i.e. community ascending, then region name lexicographically within a community.
 *
 * Note: NOT sorted by p_adjusted. Although location_enrichment() internally sorts by
 * p_adjusted, the CLI re-sorts after merging all regions, so the final row order
 * is determined by (community, region). An earlier C version sorted by (community, region_idx),
 * where region_idx is the column order in the localization table rather than lexicographic order, so it also mismatched.
 */
static int row_before(const Row *a, const Row *b, char **regions)
{
    if (a->community != b->community) return a->community < b->community;
    return strcmp(regions[a->region_idx], regions[b->region_idx]) < 0;
}

/* ============================================================
 * Localization table reading
 * ============================================================ */typedef struct {
    char **genes;        /* gene names */
    size_t n;
    size_t cap;
    char **regions;      /* region column names */
    int n_regions;
    uint8_t **marks;     /* marks[region_idx][gene_idx] = 1 means belongs to that region */
} GeneLoc;

static void geneloc_free(GeneLoc *g)
{
    for (size_t i = 0; i < g->n; i++) free(g->genes[i]);
    free(g->genes);
    for (int i = 0; i < g->n_regions; i++) {
        free(g->regions[i]);
        free(g->marks[i]);
    }
    free(g->regions);
    free(g->marks);
    memset(g, 0, sizeof(*g));
}

/*
 * Read the localization table. Supported layouts:
 *   1. one gene column + several region columns
 *   2. two columns gene_id, gene_name + several region columns (e.g. gene_loc.no_last2.csv)
 *   3. first column is an index, plus a gene column
 *
 * Order for determining the gene column:
 *   --gene-col given > column named gene > (based on communities gene form) gene_name / gene_id > column 0
 *
 * prefer_ensg is inferred by the caller from the gene form in communities.tsv:
 *   prefer gene_id when genes are ENSG-like, otherwise gene_name -- so keys on both sides match.
 */
static int read_gene_loc(const char *path, GeneLoc *out, double target_value,
                         const char *gene_col_name, int prefer_ensg)
{
    memset(out, 0, sizeof(*out));

    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: localization table does not exist: %s\n", path);
        return 0;
    }

    char *line = NULL;
    size_t cap = 0;

    if (!read_line(f, &line, &cap)) {
        fprintf(stderr, "ERROR: localization table is empty: %s\n", path);
        fclose(f);
        free(line);
        return 0;
    }

    strip_bom(line);

    /* Localization tables are usually comma-separated, but tab is allowed too */
    char delim = ',';
    if (strchr(line, '\t') && !strchr(line, ',')) delim = '\t';

    int max_fields = 256;
    char **header = (char **)xcalloc((size_t)max_fields, sizeof(char *));
    int nh = split_delim(line, header, max_fields, delim);

    if (nh == 0) {
        fprintf(stderr, "ERROR: localization table header is empty\n");
        fclose(f);
        free(header);
        free(line);
        return 0;
    }

    /* Find the gene column */
    int gene_idx = -1;

    if (gene_col_name) {
        for (int i = 0; i < nh; i++) {
            if (!strcmp(trim(header[i]), gene_col_name)) { gene_idx = i; break; }
        }
        if (gene_idx < 0) {
            fprintf(stderr, "ERROR: column %s given by --gene-col is absent from the localization table; actual columns: ",
                    gene_col_name);
            for (int i = 0; i < nh; i++)
                fprintf(stderr, "%s%s", i ? ", " : "", header[i]);
            fprintf(stderr, "\n");
            fclose(f);
            free(header);
            free(line);
            return 0;
        }
    } else {
        static const char *PREF_ENSG[] = {
            "gene", "gene_id", "gene_name", "symbol", "gene_symbol", NULL
        };
        static const char *PREF_SYMBOL[] = {
            "gene", "gene_name", "gene_id", "symbol", "gene_symbol", NULL
        };
        const char **preferred = prefer_ensg ? PREF_ENSG : PREF_SYMBOL;
        for (int k = 0; preferred[k] && gene_idx < 0; k++) {
            for (int i = 0; i < nh; i++) {
                if (!strcmp(trim(header[i]), preferred[k])) { gene_idx = i; break; }
            }
        }
        if (gene_idx < 0) {
            /* Fall back to column 0 */
            gene_idx = 0;
            fprintf(stderr,
                "[local] the localization table has no gene/gene_name/gene_id column; falling back to column 0 (%s) as the gene id\n",
                header[0]);
        }
    }

    /* If gene_id was selected and the table also has gene_name, print a hint (helps debug mismatches) */
    if (!strcmp(trim(header[gene_idx]), "gene_id")) {
        for (int i = 0; i < nh; i++) {
            if (!strcmp(trim(header[i]), "gene_name")) {
                fprintf(stderr,
                    "[local] NOTE: using the gene_id column as the gene id; if communities.tsv holds"
                    " gene names, switch to --gene-col gene_name\n");
                break;
            }
        }
    }

    /* Collect region columns */
    out->regions = (char **)xcalloc((size_t)nh, sizeof(char *));
    int *region_idx = (int *)xcalloc((size_t)nh, sizeof(int));

    for (int i = 0; i < nh; i++) {
        if (i == gene_idx) continue;
        char *name = trim(header[i]);
        if (is_metadata_column(name)) continue;
        out->regions[out->n_regions] = xstrdup(name);
        region_idx[out->n_regions] = i;
        out->n_regions++;
    }

    if (out->n_regions == 0) {
        fprintf(stderr, "ERROR: the localization table has no usable region column.\n");
        fclose(f);
        free(header);
        free(region_idx);
        free(line);
        geneloc_free(out);
        return 0;
    }

    /* Read data rows */
    size_t gene_cap = 1024;
    out->genes = (char **)xmalloc(gene_cap * sizeof(char *));
    out->marks = (uint8_t **)xcalloc((size_t)out->n_regions, sizeof(uint8_t *));
    size_t mark_cap = 1024;
    for (int r = 0; r < out->n_regions; r++) {
        out->marks[r] = (uint8_t *)xcalloc(mark_cap, 1);
    }

    while (read_line(f, &line, &cap)) {
        char *fields[256];
        int nf = split_delim(line, fields, 256, delim);
        if (nf <= gene_idx) continue;

        char *gene = trim(fields[gene_idx]);
        if (!*gene) continue;

        if (out->n == gene_cap) {
            gene_cap *= 2;
            out->genes = (char **)xrealloc(out->genes, gene_cap * sizeof(char *));
        }
        if (out->n == mark_cap) {
            mark_cap *= 2;
            for (int r = 0; r < out->n_regions; r++) {
                out->marks[r] = (uint8_t *)xrealloc(out->marks[r], mark_cap);
                memset(out->marks[r] + out->n, 0, mark_cap - out->n);
            }
        }

        out->genes[out->n] = xstrdup(gene);

        for (int r = 0; r < out->n_regions; r++) {
            int col = region_idx[r];
            if (col >= nf) continue;
            double v = atof(fields[col]);
            out->marks[r][out->n] = (v == target_value) ? 1 : 0;
        }

        out->n++;
    }

    fclose(f);
    free(header);
    free(region_idx);
    free(line);
    return 1;
}

/* ============================================================
 * Main entry point
 * ============================================================ */

int cmd_local_annotate(int argc, char **argv)
{
    const char *communities_path = NULL;
    const char *gene_loc_path = NULL;
    const char *outdir = NULL;
    const char *gene_col = NULL;
    double target_value = 1.0;
    const char *alternative = "greater";
    const char *fdr_method = "fdr_bh";

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-c") || !strcmp(a, "--communities")) {
            if (++i >= argc) die("--communities requires a path");
            communities_path = argv[i];
        } else if (!strcmp(a, "--gene-loc")) {
            if (++i >= argc) die("--gene-loc requires a path");
            gene_loc_path = argv[i];
        } else if (!strcmp(a, "--gene-col")) {
            if (++i >= argc) die("--gene-col requires a column name");
            gene_col = argv[i];
        } else if (!strcmp(a, "-o") || !strcmp(a, "--outdir")) {
            if (++i >= argc) die("--outdir requires a path");
            outdir = argv[i];
        } else if (!strcmp(a, "--target-value")) {
            if (++i >= argc) die("--target-value requires a number");
            target_value = atof(argv[i]);
        } else if (!strcmp(a, "--alternative")) {
            if (++i >= argc) die("--alternative requires a value");
            alternative = argv[i];
        } else if (!strcmp(a, "--fdr-method")) {
            if (++i >= argc) die("--fdr-method requires a value");
            fdr_method = argv[i];
        } else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            printf(
                "Usage: rnacola-c local-annotate -c communities.tsv --gene-loc gene_loc.csv -o OUTDIR\n"
                "  --gene-col NAME         column in the localization table used as the gene id\n"
                "                          (default order: gene > gene_name > gene_id > column 0)\n"
                "  --target-value V        target value in region columns (default 1)\n"
                "  --alternative A         greater | less | two-sided (default greater)\n"
                "  --fdr-method M          multiple-testing correction (only fdr_bh supported)\n"
                "\n"
                "Localization table layout: one gene id column plus several region columns;\n  a value of 1 means the gene belongs to that region.\n"
                "  gene_id, gene_name, symbol and gene_symbol are metadata and are not tested.\n"
                "  when communities.tsv holds gene names, use the gene_name column;\n"
                "  when it holds ENSG ids, use the gene_id column (or pass --gene-col explicitly).\n"
            );
            return 0;
        } else {
            fprintf(stderr, "unknown option: %s\n", a);
            return 2;
        }
    }

    if (!communities_path || !gene_loc_path || !outdir) {
        die("missing -c / --gene-loc / -o");
    }

    if (strcmp(fdr_method, "fdr_bh") != 0) {
        fprintf(stderr, "WARNING: the C build implements fdr_bh only; ignoring --fdr-method %s\n", fdr_method);
    }

    FisherAlt alt = ALT_GREATER;
    if (!strcmp(alternative, "less")) alt = ALT_LESS;
    else if (!strcmp(alternative, "two-sided") || !strcmp(alternative, "two_sided")) alt = ALT_TWO_SIDED;

    /* ---- Read communities ---- */

    CommList comms;
    commlist_init(&comms);

    if (!read_communities(communities_path, &comms)) {
        commlist_free(&comms);
        return 2;
    }

    if (comms.n == 0) {
        fprintf(stderr, "ERROR: the communities file contains no gene.\n");
        commlist_free(&comms);
        return 1;
    }

    /* ---- Read localization table ---- */

    /* First check whether communities genes are ENSG-like; decides gene_id or gene_name for the localization table */
    int prefer_ensg = 0;
    if (comms.n > 0) {
        size_t n_ensg = 0, n_check = comms.n < 50 ? comms.n : 50;
        for (size_t i = 0; i < n_check; i++)
            if (looks_like_ensg(comms.items[i].gene)) n_ensg++;
        prefer_ensg = (n_ensg * 2 > n_check);
    }

    GeneLoc loc;
    if (!read_gene_loc(gene_loc_path, &loc, target_value, gene_col, prefer_ensg)) {
        commlist_free(&comms);
        return 2;
    }

    fprintf(stderr, "[local] %d region column(s): ", loc.n_regions);
    for (int r = 0; r < loc.n_regions; r++) {
        fprintf(stderr, "%s%s", r ? ", " : "", loc.regions[r]);
    }
    fprintf(stderr, "\n");

    /* ---- community -> gene set, and the union as background ---- */

    /* Deduplicate and sort community ids */
    int32_t *comm_ids = (int32_t *)xmalloc(comms.n * sizeof(int32_t));
    size_t n_ids = 0;
    for (size_t i = 0; i < comms.n; i++) {
        int32_t c = comms.items[i].community;
        int found = 0;
        for (size_t j = 0; j < n_ids; j++) {
            if (comm_ids[j] == c) { found = 1; break; }
        }
        if (!found) comm_ids[n_ids++] = c;
    }
    qsort(comm_ids, n_ids, sizeof(int32_t), cmp_i32);

    /* Background: union of all community genes */
    StrMap background;
    strmap_init(&background);
    for (size_t i = 0; i < comms.n; i++) {
        strmap_get_or_add(&background, comms.items[i].gene);
    }

    size_t total_genes = background.n;

    /* ---- Test region by region ---- */

    size_t row_cap = n_ids * (size_t)loc.n_regions + 16;
    Row *rows = (Row *)xmalloc(row_cap * sizeof(Row));
    size_t n_rows = 0;

    for (int r = 0; r < loc.n_regions; r++) {
        /* Marker gene set of this region, restricted to the background */
        StrMap target;
        strmap_init(&target);

        for (size_t i = 0; i < loc.n; i++) {
            if (!loc.marks[r][i]) continue;
            const char *g = loc.genes[i];
            if (strmap_find(&background, g) == (size_t)-1) continue;
            strmap_get_or_add(&target, g);
        }

        int target_total = (int)target.n;

        if (target_total == 0 || total_genes == 0) {
            fprintf(stderr, "[local] region %s: no overlap with the community genes, skipped\n", loc.regions[r]);
            strmap_free(&target);
            continue;
        }

        double background_fraction = (double)target_total / (double)total_genes;

        /*
         * Start row of this region, used for within-region BH correction.
         *
         * Important: the Python CLI calls location_enrichment() separately per region, and
         * location_enrichment() does fdr_bh over the "this region x all communities" p-values.
         * So the correction scope is "communities of one region", not "regions x communities".
         * An earlier C version corrected all rows together, crushing p_adjusted to 1,
         * totally mismatching Python (0.44~1).
         */
        size_t region_start = n_rows;

        for (size_t ci = 0; ci < n_ids; ci++) {
            int32_t cid = comm_ids[ci];

            /* Collect the genes of this community (deduplicated) */
            StrMap members;
            strmap_init(&members);
            for (size_t i = 0; i < comms.n; i++) {
                if (comms.items[i].community == cid) {
                    strmap_get_or_add(&members, comms.items[i].gene);
                }
            }

            int comm_size = (int)members.n;
            if (comm_size == 0) {
                strmap_free(&members);
                continue;
            }

            int overlap = 0;
            for (size_t i = 0; i < members.n; i++) {
                if (strmap_find(&target, members.names[i]) != (size_t)-1) overlap++;
            }

            int a = overlap;
            int b = comm_size - overlap;
            int c = target_total - overlap;
            int d = (int)total_genes - a - b - c;

            if (b < 0 || c < 0 || d < 0) {
                fprintf(stderr,
                    "[local] WARNING: invalid contingency table for community %d x region %s"
                    " (a=%d b=%d c=%d d=%d), skipped\n",
                    cid, loc.regions[r], a, b, c, d);
                strmap_free(&members);
                continue;
            }

            double odds_ratio = NAN;
            double p_value = fisher_exact(a, b, c, d, alt, &odds_ratio);
            double expected_target = (double)comm_size * background_fraction;

            if (n_rows == row_cap) {
                row_cap *= 2;
                rows = (Row *)xrealloc(rows, row_cap * sizeof(Row));
            }

            Row *row = &rows[n_rows++];
            row->community = cid;
            row->region_idx = r;
            row->comm_size = comm_size;
            row->target_in_comm = overlap;
            row->target_fraction = (double)overlap / (double)comm_size;
            row->expected_target = expected_target;
            row->enrichment = (expected_target > 0)
                              ? (double)overlap / expected_target : NAN;
            row->odds_ratio = odds_ratio;
            row->p_value = p_value;
            row->p_adjusted = NAN;
            row->enriched = 0;

            strmap_free(&members);
        }

        /* ---- BH correction for this region ---- */

        size_t region_rows = n_rows - region_start;
        if (region_rows > 0) {
            double *rp = (double *)xmalloc(region_rows * sizeof(double));
            double *ra = (double *)xmalloc(region_rows * sizeof(double));
            for (size_t i = 0; i < region_rows; i++) rp[i] = rows[region_start + i].p_value;
            fdr_bh(rp, region_rows, ra);
            for (size_t i = 0; i < region_rows; i++) {
                rows[region_start + i].p_adjusted = ra[i];
                rows[region_start + i].enriched =
                    (ra[i] < 0.05 && rows[region_start + i].odds_ratio > 1.0) ? 1 : 0;
            }
            free(rp);
            free(ra);
        }

        strmap_free(&target);
    }

    if (n_rows == 0) {
        fprintf(stderr, "ERROR: no region produced a usable enrichment result.\n");
        free(rows);
        free(comm_ids);
        strmap_free(&background);
        commlist_free(&comms);
        geneloc_free(&loc);
        return 1;
    }

    /* ---- Count significant rows (p_adjusted already computed per region) ---- */

    int n_enriched = 0;
    for (size_t i = 0; i < n_rows; i++) {
        if (rows[i].enriched) n_enriched++;
    }

    /* ---- Sort: community ascending, then region name lexicographically ---- */

    for (size_t i = 1; i < n_rows; i++) {
        Row key = rows[i];
        size_t j = i;
        while (j > 0 && row_before(&key, &rows[j - 1], loc.regions)) {
            rows[j] = rows[j - 1];
            j--;
        }
        rows[j] = key;
    }

    /* ---- Write out ---- */

    mkdir_p(outdir);

    char path[4096];
    snprintf(path, sizeof(path), "%s/local_enrichment.tsv", outdir);

    FILE *out = fopen(path, "wb");
    if (!out) {
        fprintf(stderr, "ERROR: cannot write %s\n", path);
        free(rows);
        free(comm_ids);
        strmap_free(&background);
        commlist_free(&comms);
        geneloc_free(&loc);
        return 2;
    }

    fputs("community\tregion\tcomm_size\ttarget_in_comm\ttarget_fraction\t"
          "expected_target\tenrichment\todds_ratio\tp_value\tp_adjusted\tenriched\n",
          out);

    for (size_t i = 0; i < n_rows; i++) {
        Row *row = &rows[i];

        /* Number formatting: as close to Python repr as possible */
        char enrichment_buf[32];
        if (isnan(row->enrichment)) snprintf(enrichment_buf, sizeof(enrichment_buf), "nan");
        else snprintf(enrichment_buf, sizeof(enrichment_buf), "%.17g", row->enrichment);

        char odds_buf[32];
        if (isnan(row->odds_ratio)) snprintf(odds_buf, sizeof(odds_buf), "nan");
        else if (isinf(row->odds_ratio)) snprintf(odds_buf, sizeof(odds_buf), "inf");
        else snprintf(odds_buf, sizeof(odds_buf), "%.17g", row->odds_ratio);

        fprintf(out,
            "%d\t%s\t%d\t%d\t%.17g\t%.17g\t%s\t%s\t%.17g\t%.17g\t%s\n",
            row->community,
            loc.regions[row->region_idx],
            row->comm_size,
            row->target_in_comm,
            row->target_fraction,
            row->expected_target,
            enrichment_buf,
            odds_buf,
            row->p_value,
            row->p_adjusted,
            row->enriched ? "True" : "False");
    }

    fclose(out);

    fprintf(stderr,
        "[local] region enrichment done: %zu rows, %d significant; see %s\n",
        n_rows, n_enriched, path);

    /* ---- Cleanup ---- */

    free(rows);
    free(comm_ids);
    strmap_free(&background);
    commlist_free(&comms);
    geneloc_free(&loc);

    return 0;
}
