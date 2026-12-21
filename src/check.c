/*
 * check.c -- input metadata inspection
 *
 * Mirrors the Python `rnacola check`. The C build handles tabular input (TSV/CSV) only:
 * zarr is a directory format requiring zarr/ome-zarr libraries, out of scope for the C build.
 * For directory input it prints a clear hint telling the user to use the Python check.
 *
 * Output: delimiter, column count, row count, inferred type and first few values per column, plus suggested parameters
 * (--gene-col / --x-col / --y-col / --celltype-col).
 */

#include "check.h"

#include "common.h"

#include <ctype.h>
#include <sys/stat.h>

/* ---- Column name candidates (kept in sync with metadata.py in the Python version) ---- */

static const char *GENE_COLUMN_CANDIDATES[] = {
    "feature_name", "gene", "gene_name", "gene_symbol",
    "gene_id", "target", "symbol", "Gene", NULL
};

static const char *X_COLUMN_CANDIDATES[] = {
    "x", "x_location", "global_x", "xcoord", "x_pos", "x_global", "X", NULL
};

static const char *Y_COLUMN_CANDIDATES[] = {
    "y", "y_location", "global_y", "ycoord", "y_pos", "y_global", "Y", NULL
};

static const char *CELLTYPE_COLUMN_CANDIDATES[] = {
    "cell_type", "CellType", "celltype", "cell_type_annot",
    "celltype_annot", "annotation", "cell_subtype",
    "celltype_minor", "cell_type_minor", NULL
};

/* Case-insensitive comparison */
static int ieq(const char *a, const char *b)
{
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        a++;
        b++;
    }
    return *a == '\0' && *b == '\0';
}

/*
 * Find the first column present in columns among a set of candidate names; return its index,
 * or -1 if none is found.
 */
static int find_candidate(char **columns, int n_columns, const char **candidates)
{
    for (int c = 0; candidates[c]; c++) {
        for (int i = 0; i < n_columns; i++) {
            if (ieq(columns[i], candidates[c])) return i;
        }
    }
    return -1;
}

/* ---- Type inference ---- */

typedef enum {
    COL_EMPTY = 0,
    COL_INT,
    COL_FLOAT,
    COL_STR
} ColType;

static const char *coltype_name(ColType t)
{
    switch (t) {
        case COL_INT:   return "int";
        case COL_FLOAT: return "float";
        case COL_STR:   return "str";
        default:        return "empty";
    }
}

/*
 * Check whether a string as a whole is an integer / float.
 * Returns COL_INT / COL_FLOAT / COL_STR.
 */
static ColType classify_value(const char *s)
{
    if (!s || !*s) return COL_EMPTY;

    char *end = NULL;
    strtod(s, &end);
    if (end == s) return COL_STR;

    /* Allow trailing whitespace */
    while (*end == ' ' || *end == '\t') end++;
    if (*end != '\0') return COL_STR;

    /* No decimal point / exponent -> integer */
    int has_dot = 0;
    for (const char *p = s; *p; p++) {
        if (*p == '.' || *p == 'e' || *p == 'E') { has_dot = 1; break; }
    }

    return has_dot ? COL_FLOAT : COL_INT;
}

/* Merge type inference results from two columns (int + float = float; any str overrides others). */
static ColType merge_type(ColType a, ColType b)
{
    if (a == COL_EMPTY) return b;
    if (b == COL_EMPTY) return a;
    if (a == COL_STR || b == COL_STR) return COL_STR;
    if (a == COL_FLOAT || b == COL_FLOAT) return COL_FLOAT;
    return COL_INT;
}

/* ---- Delimiter detection ---- */

/*
 * Count occurrences of candidate delimiters in the first few lines; pick the one whose per-line
 * counts are the most consistent and largest. Returns ',' or '\t'; default ','.
 */
static char detect_delimiter(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) return ',';

    char *line = NULL;
    size_t cap = 0;

    const char candidates[2] = { '\t', ',' };
    long counts[2] = { 0, 0 };
    int lines = 0;

    /* Include the header in the count as well; only consistency matters */
    while (lines < 20 && read_line(f, &line, &cap)) {
        for (int k = 0; k < 2; k++) {
            long n = 0;
            for (const char *p = line; *p; p++) {
                if (*p == candidates[k]) n++;
            }
            counts[k] += n;
        }
        lines++;
    }

    free(line);
    fclose(f);

    if (lines == 0) return ',';
    if (counts[0] > counts[1]) return '\t';
    return ',';
}

/* ---- Row counting ---- */

/*
 * Count newlines in binary mode to get the data row count (excluding the header).
 * When count_header is 1, returns total lines minus one.
 */
static long count_data_rows(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) return -1;

    long newlines = 0;
    int last_was_newline = 1;
    int c;

    while ((c = fgetc(f)) != EOF) {
        if (c == '\n') {
            newlines++;
            last_was_newline = 1;
        } else {
            last_was_newline = 0;
        }
    }

    fclose(f);

    /* A final line without a trailing newline still counts as a row */
    long total = newlines + (last_was_newline ? 0 : 1);

    /* Subtract the header */
    return total > 0 ? total - 1 : 0;
}

/* ---- Main entry point ---- */

int cmd_check(int argc, char **argv)
{
    const char *input = NULL;
    int count_rows = 1;
    int sample_rows = 200;
    int quiet = 0;

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-i") || !strcmp(a, "--input")) {
            if (++i >= argc) die("--input requires a path");
            input = argv[i];
        } else if (!strcmp(a, "--no-count-rows")) {
            count_rows = 0;
        } else if (!strcmp(a, "--sample-rows")) {
            if (++i >= argc) die("--sample-rows requires a number");
            sample_rows = atoi(argv[i]);
        } else if (!strcmp(a, "--quiet") || !strcmp(a, "-q")) {
            quiet = 1;
        } else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            printf(
                "Usage: rnacola-c check -i INPUT.tsv [options]\n"
                "  --no-count-rows       skip row counting (faster on large files)\n"
                "  --sample-rows N       rows sampled per column for type inference (default 200)\n"
                "  --quiet               print only the suggestions section\n"
                "\n"
                "NOTE: the C build of check supports TSV/CSV only. zarr is a directory format,\n"
                "      use the Python build instead: rnacola check -i <zarr-dir>\n"
            );
            return 0;
        } else {
            fprintf(stderr, "unknown option: %s\n", a);
            return 2;
        }
    }

    if (!input) die("missing -i / --input");

    /* ---- Detect input type ---- */

    struct stat st;
    if (stat(input, &st) != 0) {
        fprintf(stderr, "ERROR: input does not exist: %s\n", input);
        return 2;
    }

    if (S_ISDIR(st.st_mode)) {
        fprintf(stderr,
            "ERROR: the C build of check does not accept a directory (zarr) input: %s\n"
            "       zarr needs the zarr/ome-zarr libraries; use the Python build:\n"
            "         rnacola check -i %s\n",
            input, input);
        return 2;
    }

    char delim = detect_delimiter(input);

    FILE *f = fopen(input, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: cannot open: %s\n", input);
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

    /* ---- Header ---- */

    /*
     * split_delim returns pointers into the line buffer. The line buffer is
     * reused by read_line afterwards, so header fields must be deep-copied at once;
     * otherwise column names become fragments of later data and free(columns[i]) frees interior pointers.
     */
    int max_fields = 64;
    char *raw_fields[64];
    int n_columns = split_delim(line, raw_fields, max_fields, delim);

    if (n_columns == 0) {
        fprintf(stderr, "ERROR: header is empty: %s\n", input);
        fclose(f);
        free(line);
        return 2;
    }

    char **columns = (char **)xcalloc((size_t)n_columns, sizeof(char *));
    for (int i = 0; i < n_columns; i++) {
        columns[i] = xstrdup(raw_fields[i]);
    }

    /* ---- Sample to infer types + collect sample values ---- */

    ColType *types = (ColType *)xcalloc((size_t)n_columns, sizeof(ColType));
    for (int i = 0; i < n_columns; i++) types[i] = COL_EMPTY;

    char **samples = (char **)xcalloc((size_t)n_columns * 3, sizeof(char *));
    int *n_samples = (int *)xcalloc((size_t)n_columns, sizeof(int));

    int sampled = 0;
    while (sampled < sample_rows && read_line(f, &line, &cap)) {
        char *fields[64];
        int nf = split_delim(line, fields, 64, delim);
        if (nf == 0) continue;

        for (int i = 0; i < n_columns && i < nf; i++) {
            ColType t = classify_value(fields[i]);
            types[i] = merge_type(types[i], t);

            if (n_samples[i] < 3 && fields[i][0] != '\0') {
                samples[i * 3 + n_samples[i]] = xstrdup(fields[i]);
                n_samples[i]++;
            }
        }

        sampled++;
    }

    fclose(f);
    free(line);

    /* ---- Row count ---- */

    long n_rows = -1;
    if (count_rows) n_rows = count_data_rows(input);

    /* ---- Suggested parameters ---- */

    int gene_idx = find_candidate(columns, n_columns, GENE_COLUMN_CANDIDATES);
    int x_idx = find_candidate(columns, n_columns, X_COLUMN_CANDIDATES);
    int y_idx = find_candidate(columns, n_columns, Y_COLUMN_CANDIDATES);
    int ct_idx = find_candidate(columns, n_columns, CELLTYPE_COLUMN_CANDIDATES);

    /* ---- Output ---- */

    char rule[96];
    int width = 78;

    if (!quiet) {
        memset(rule, '=', (size_t)width);
        rule[width] = '\0';
        printf("%s\n", rule);
        printf("== input\n");
        printf("%s\n", rule);
        printf("path: %s\n", input);
        printf("kind: tabular file (delimiter %s)\n", delim == '\t' ? "\\t" : ",");
        printf("columns: %d\n", n_columns);
        if (n_rows >= 0) {
            printf("rows: %ld\n", n_rows);
        } else {
            printf("rows: not counted (--no-count-rows)\n");
        }
        printf("sampled rows: %d\n", sampled);
        printf("\n");

        memset(rule, '=', (size_t)width);
        rule[width] = '\0';
        printf("%s\n", rule);
        printf("== columns\n");
        printf("%s\n", rule);

        for (int i = 0; i < n_columns; i++) {
            char sample_text[256];
            sample_text[0] = '\0';
            for (int s = 0; s < n_samples[i]; s++) {
                if (s) strncat(sample_text, ", ", sizeof(sample_text) - strlen(sample_text) - 1);
                strncat(sample_text, samples[i * 3 + s],
                        sizeof(sample_text) - strlen(sample_text) - 1);
            }
            printf("  %-28s %-6s %s\n",
                   columns[i], coltype_name(types[i]), sample_text);
        }
        printf("\n");
    }

    printf("== suggestions %s\n", quiet ? "" : "");
    if (gene_idx >= 0) {
        printf("  --gene-col      %s\n", columns[gene_idx]);
        printf("  --x-col         %s\n", columns[x_idx >= 0 ? x_idx : 0]);
        printf("  --y-col         %s\n", columns[y_idx >= 0 ? y_idx : 0]);
        if (ct_idx >= 0) {
            printf("  --celltype-col  %s\n", columns[ct_idx]);
        } else {
            printf("  --celltype-col  (not found; specify it manually or use --permutation-mode global)\n");
        }
    } else {
        printf("  (no gene column detected; specify one with --gene-col)\n");
    }

    /* Missing column warnings */
    if (x_idx < 0) printf("  WARNING: no x coordinate column detected\n");
    if (y_idx < 0) printf("  WARNING: no y coordinate column detected\n");

    if (!quiet) {
        printf("\n");
        printf("  next:\n");
        printf("    rnacola-c clscore -i %s -o pair.result.tsv \\\n", input);
        if (gene_idx >= 0) {
            printf("        --gene-col %s --x-col %s --y-col %s",
                   columns[gene_idx],
                   columns[x_idx >= 0 ? x_idx : 0],
                   columns[y_idx >= 0 ? y_idx : 0]);
            if (ct_idx >= 0) {
                printf(" \\\n        --celltype-col %s", columns[ct_idx]);
            }
            printf("\n");
        }
    }

    /* ---- Cleanup ---- */

    for (int i = 0; i < n_columns; i++) {
        free(columns[i]);
        for (int s = 0; s < n_samples[i]; s++) free(samples[i * 3 + s]);
    }
    free(columns);
    free(samples);
    free(n_samples);
    free(types);

    return 0;
}
