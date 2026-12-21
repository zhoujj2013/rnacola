/*
 * main.c -- unified entry point of the v4 C project
 *
 * Subcommands:
 *   check           input metadata inspection (TSV/CSV only)
 *   clscore         Stage 1 colocalization (built in, direct function call)
 *   community       Leiden community detection
 *   go-annotate     DAVID GO enrichment (needs libcurl)
 *   local-annotate  Fisher enrichment of communities x subcellular regions
 *   run             chain clscore -> community -> go-annotate -> local-annotate
 *
 * Note: the Stage 1 core lives in clscore.c (verified, numpy RNG reproduced).
 * At compile time clscore_stage1.c renames its main() to clscore_main() and
 * compiles it into the same executable, so it is called here as a normal function:
 * no separate clscore binary and no fork/exec subprocess.
 */

#include "check.h"
#include "clscore.h"
#include "community.h"
#include "go.h"
#include "local.h"

#include "common.h"

#include <sys/stat.h>
#include <sys/types.h>

#define RNACOLA_VERSION "0.4.0-c"

/* ============================================================
 * Stage 1: call the built-in clscore directly
 * ============================================================ */

/*
 * Previously this was "find the clscore executable in the same directory + fork/exec".
 * Now clscore.c is compiled into rnacola-c via clscore_stage1.c (its main is
 * renamed to clscore_main), so it can be called directly as a function:
 *   - no extra binary to distribute;
 *   - no fork, saving a process creation and memory copy;
 *   - no more PATH / same-directory lookup failures.
 *
 * The argument convention is unchanged: argv[0] is the program name, argv[1..] are clscore options.
 * Add an argv[0] here and append the caller's arguments as-is.
 */
static int run_clscore(const char *argv0, int argc, char **argv)
{
    char **args = (char **)xmalloc((size_t)(argc + 2) * sizeof(char *));
    args[0] = (char *)argv0;
    for (int i = 0; i < argc; i++) args[i + 1] = argv[i];
    args[argc + 1] = NULL;

    int rc = clscore_main(argc + 1, args);
    free(args);
    return rc;
}

/* ============================================================
 * Help
 * ============================================================ */

static void print_usage(const char *prog)
{
    printf(
        "RNAcola v%s -- spatial transcriptomics gene co-localization analysis (C implementation)\n"
        "\n"
        "Usage: %s <subcommand> [options]\n"
        "\n"
        "Subcommands:\n"
        "  check           inspect a TSV/CSV input: columns, types and suggested options\n"
        "  clscore         Stage 1: gene-pair co-localization (built in)\n"
        "  community       Stage 2-1: build the co-localization network and run Leiden\n"
        "  go-annotate     Stage 2-2: DAVID GO enrichment per community (needs libcurl)\n"
        "  local-annotate  Stage 2-3: Fisher enrichment of communities x subcellular regions\n"
        "  run             chain clscore -> community -> go-annotate -> local-annotate\n"
        "\n"
        "Options:\n"
        "  -h, --help      show this help\n"
        "  -V, --version   show the version\n"
        "\n"
        "Examples:\n"
        "  # 1. inspect the columns in the input\n"
        "  %s check -i transcripts.csv\n"
        "\n"
        "  # 2. compute co-localization\n"
        "  %s clscore -i transcripts.csv -o pair.tsv \\\n"
        "        --tile-size 100 --max-radius 2.0 --n-permutations 100\n"
        "\n"
        "  # 3. detect communities\n"
        "  %s community -i pair.tsv -o ./out --pval-threshold 0.05\n"
        "\n"
        "  # 4. GO enrichment (needs --email and --gtf; results are not filtered)\n"
        "  %s go-annotate -c ./out/communities.tsv -o ./out \\\n"
        "        --email you@example.com \\\n"
        "        --gtf /path/to/gencode.annotation.gtf\n"
        "\n"
        "  # 5. region enrichment\n"
        "  %s local-annotate -c ./out/communities.tsv \\\n"
        "        --gene-loc gene_loc.csv -o ./out\n"
        "\n"
        "  # 6. run all four stages at once\n"
        "  %s run -i transcripts.csv -o ./out --email you@example.com \\\n"
        "        --gtf /path/to/gencode.annotation.gtf \\\n"
        "        --gene-loc gene_loc.csv\n"
        "\n"
        "NOTE: the C build writes tables only, with no plotting.\n"
        "      the C build of check does not accept zarr directory input; use the Python build.\n",
        RNACOLA_VERSION, prog, prog, prog, prog, prog, prog, prog);
}

/* ============================================================
 * run: chain the four stages
 * ============================================================ */

static int cmd_run(const char *argv0, int argc, char **argv)
{
    /* First pick out run's own arguments; pass the rest to clscore as-is */
    const char *input = NULL;
    const char *outdir = NULL;
    const char *gene_loc = NULL;
    const char *gene_col = NULL;
    const char *email = NULL;
    const char *go_categories = NULL;
    const char *gtf_path = NULL;
    const char *ensg_map_path = NULL;
    int skip_go = 0;
    double pval_threshold = 0.05;
    double go_pval_threshold = 1.0;   /* no filtering by default: keep all GO results */
    int go_min_gene_count = 1;        /* no filtering by default */
    double resolution = 1.0;
    uint64_t seed = 42;
    int min_community_size = 1;
    int clscore_argc = 0;

    char **clscore_argv = (char **)xmalloc((size_t)(argc + 1) * sizeof(char *));

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];

        if (!strcmp(a, "-i") || !strcmp(a, "--input")) {
            if (++i >= argc) die("--input requires a path");
            input = argv[i];
        } else if (!strcmp(a, "-o") || !strcmp(a, "--outdir")) {
            if (++i >= argc) die("--outdir requires a path");
            outdir = argv[i];
        } else if (!strcmp(a, "--gene-loc")) {
            if (++i >= argc) die("--gene-loc requires a path");
            gene_loc = argv[i];
        } else if (!strcmp(a, "--gene-loc-col")) {
            if (++i >= argc) die("--gene-loc-col requires a column name");
            gene_col = argv[i];
        } else if (!strcmp(a, "--email")) {
            if (++i >= argc) die("--email requires an address");
            email = argv[i];
        } else if (!strcmp(a, "--go-categories")) {
            if (++i >= argc) die("--go-categories requires a value");
            go_categories = argv[i];
        } else if (!strcmp(a, "--gtf")) {
            if (++i >= argc) die("--gtf requires a path");
            gtf_path = argv[i];
        } else if (!strcmp(a, "--ensg-map")) {
            if (++i >= argc) die("--ensg-map requires a path");
            ensg_map_path = argv[i];
        } else if (!strcmp(a, "--skip-go")) {
            skip_go = 1;
        } else if (!strcmp(a, "--pval-threshold")) {
            if (++i >= argc) die("--pval-threshold requires a number");
            pval_threshold = atof(argv[i]);
        } else if (!strcmp(a, "--go-pval-threshold")) {
            if (++i >= argc) die("--go-pval-threshold requires a number");
            go_pval_threshold = atof(argv[i]);
        } else if (!strcmp(a, "--go-min-gene-count")) {
            if (++i >= argc) die("--go-min-gene-count requires a number");
            go_min_gene_count = atoi(argv[i]);
        } else if (!strcmp(a, "--resolution")) {
            if (++i >= argc) die("--resolution requires a number");
            resolution = atof(argv[i]);
        } else if (!strcmp(a, "--random-seed")) {
            if (++i >= argc) die("--random-seed requires a number");
            seed = strtoull(argv[i], NULL, 10);
        } else if (!strcmp(a, "--min-community-size")) {
            if (++i >= argc) die("--min-community-size requires a number");
            min_community_size = atoi(argv[i]);
        } else {
            /* Pass everything else to clscore */
            clscore_argv[clscore_argc++] = argv[i];
        }
    }

    if (!input || !outdir) die("run requires -i and -o");

    mkdir_p(outdir);

    /* ---- Stage 1 ---- */

    char pair_path[4096];
    snprintf(pair_path, sizeof(pair_path), "%s/pair.result.tsv", outdir);

    /* Make sure clscore's output argument is pair_path */
    char **final_argv = (char **)xmalloc((size_t)(clscore_argc + 8) * sizeof(char *));
    int n = 0;
    int has_output = 0;
    int has_input = 0;

    for (int i = 0; i < clscore_argc; i++) {
        if (!strcmp(clscore_argv[i], "-o") || !strcmp(clscore_argv[i], "--output")) {
            has_output = 1;
        }
        if (!strcmp(clscore_argv[i], "-i") || !strcmp(clscore_argv[i], "--input")) {
            has_input = 1;
        }
    }

    /* -i / -o were consumed by run itself; pass them back to clscore */
    if (!has_input) {
        final_argv[n++] = (char *)"-i";
        final_argv[n++] = (char *)input;
    }

    for (int i = 0; i < clscore_argc; i++) {
        final_argv[n++] = clscore_argv[i];
    }

    if (!has_output) {
        final_argv[n++] = (char *)"-o";
        final_argv[n++] = pair_path;
    }

    fprintf(stderr, "=== stage 1/4: clscore ===\n");
    int rc = run_clscore(argv0, n, final_argv);
    free(final_argv);
    free(clscore_argv);

    if (rc != 0) {
        fprintf(stderr, "ERROR: stage 1 (clscore) failed with exit code %d\n", rc);
        return rc;
    }

    /* ---- Stage 2 ---- */

    char comm_argv_buf[12][4096];
    char *comm_argv[12];
    int cn = 0;

    snprintf(comm_argv_buf[cn], 4096, "-i"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(comm_argv_buf[cn], 4096, "%s", pair_path); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(comm_argv_buf[cn], 4096, "-o"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(comm_argv_buf[cn], 4096, "%s", outdir); comm_argv[cn] = comm_argv_buf[cn]; cn++;

    char buf[64];
    snprintf(comm_argv_buf[cn], 4096, "--pval-threshold"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(buf, sizeof(buf), "%.17g", pval_threshold);
    snprintf(comm_argv_buf[cn], 4096, "%s", buf); comm_argv[cn] = comm_argv_buf[cn]; cn++;

    snprintf(comm_argv_buf[cn], 4096, "--resolution"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(buf, sizeof(buf), "%.17g", resolution);
    snprintf(comm_argv_buf[cn], 4096, "%s", buf); comm_argv[cn] = comm_argv_buf[cn]; cn++;

    snprintf(comm_argv_buf[cn], 4096, "--random-seed"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(buf, sizeof(buf), "%llu", (unsigned long long)seed);
    snprintf(comm_argv_buf[cn], 4096, "%s", buf); comm_argv[cn] = comm_argv_buf[cn]; cn++;

    snprintf(comm_argv_buf[cn], 4096, "--min-community-size"); comm_argv[cn] = comm_argv_buf[cn]; cn++;
    snprintf(buf, sizeof(buf), "%d", min_community_size);
    snprintf(comm_argv_buf[cn], 4096, "%s", buf); comm_argv[cn] = comm_argv_buf[cn]; cn++;

    fprintf(stderr, "=== stage 2/4: community ===\n");
    rc = cmd_community(cn, comm_argv);
    if (rc != 0) {
        fprintf(stderr, "ERROR: stage 2 (community) failed with exit code %d\n", rc);
        return rc;
    }

    char comm_path[4096];
    snprintf(comm_path, sizeof(comm_path), "%s/communities.tsv", outdir);

    /* ---- Stage 3: go-annotate ---- */

    if (skip_go) {
        fprintf(stderr, "=== stage 3/4: go-annotate (skipped by --skip-go) ===\n");
    } else if (!email) {
        fprintf(stderr,
            "=== stage 3/4: go-annotate ===\n"
            "WARNING: no --email given; skipping GO enrichment.\n"
            "         DAVID needs a registered email for authentication; pass --email to enable this stage.\n");
    } else if (!gtf_path && !ensg_map_path) {
        fprintf(stderr,
            "=== stage 3/4: go-annotate ===\n"
            "WARNING: neither --gtf nor --ensg-map given; skipping GO enrichment.\n"
            "         go-annotate needs a GTF to map gene names to ENSEMBL gene ids\n"
            "         (or a legacy --ensg-map table). Pass --gtf to enable this stage.\n");
    } else {
        char go_argv_buf[18][4096];
        char *go_argv[18];
        int gn = 0;

        snprintf(go_argv_buf[gn], 4096, "-c"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "%s", comm_path); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "-o"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "%s", outdir); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "--email"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "%s", email); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "--community"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "all"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "--pval-threshold"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(buf, sizeof(buf), "%.17g", go_pval_threshold);
        snprintf(go_argv_buf[gn], 4096, "%s", buf); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(go_argv_buf[gn], 4096, "--min-gene-count"); go_argv[gn] = go_argv_buf[gn]; gn++;
        snprintf(buf, sizeof(buf), "%d", go_min_gene_count);
        snprintf(go_argv_buf[gn], 4096, "%s", buf); go_argv[gn] = go_argv_buf[gn]; gn++;

        if (ensg_map_path) {
            /* Explicit legacy mapping table takes priority; go-annotate ignores --gtf */
            snprintf(go_argv_buf[gn], 4096, "--ensg-map"); go_argv[gn] = go_argv_buf[gn]; gn++;
            snprintf(go_argv_buf[gn], 4096, "%s", ensg_map_path); go_argv[gn] = go_argv_buf[gn]; gn++;
        } else {
            snprintf(go_argv_buf[gn], 4096, "--gtf"); go_argv[gn] = go_argv_buf[gn]; gn++;
            snprintf(go_argv_buf[gn], 4096, "%s", gtf_path); go_argv[gn] = go_argv_buf[gn]; gn++;
        }

        if (go_categories) {
            snprintf(go_argv_buf[gn], 4096, "--categories"); go_argv[gn] = go_argv_buf[gn]; gn++;
            snprintf(go_argv_buf[gn], 4096, "%s", go_categories); go_argv[gn] = go_argv_buf[gn]; gn++;
        }

        fprintf(stderr, "=== stage 3/4: go-annotate ===\n");
        rc = cmd_go_annotate(gn, go_argv);

        /* GO depends on an external service; failure is not fatal: continue to region enrichment */
        if (rc != 0) {
            fprintf(stderr,
                "WARNING: stage 3 (go-annotate) did not fully succeed (exit code %d); continuing with stage 4.\n"
                "         see the stage 3 stderr output for the reason.\n", rc);
        }
    }

    /* ---- Stage 4: local-annotate ---- */

    if (!gene_loc) {
        fprintf(stderr, "=== stage 4/4: local-annotate ===\n");
        fprintf(stderr, "WARNING: no --gene-loc given; skipping stage 4 (local-annotate).\n");
        fprintf(stderr, "all stages finished; results in %s\n", outdir);
        return 0;
    }

    char local_argv_buf[8][4096];
    char *local_argv[8];
    int ln = 0;

    snprintf(local_argv_buf[ln], 4096, "-c"); local_argv[ln] = local_argv_buf[ln]; ln++;
    snprintf(local_argv_buf[ln], 4096, "%s", comm_path); local_argv[ln] = local_argv_buf[ln]; ln++;
    snprintf(local_argv_buf[ln], 4096, "--gene-loc"); local_argv[ln] = local_argv_buf[ln]; ln++;
    snprintf(local_argv_buf[ln], 4096, "%s", gene_loc); local_argv[ln] = local_argv_buf[ln]; ln++;
    snprintf(local_argv_buf[ln], 4096, "-o"); local_argv[ln] = local_argv_buf[ln]; ln++;
    snprintf(local_argv_buf[ln], 4096, "%s", outdir); local_argv[ln] = local_argv_buf[ln]; ln++;

    if (gene_col) {
        snprintf(local_argv_buf[ln], 4096, "--gene-col"); local_argv[ln] = local_argv_buf[ln]; ln++;
        snprintf(local_argv_buf[ln], 4096, "%s", gene_col); local_argv[ln] = local_argv_buf[ln]; ln++;
    }

    fprintf(stderr, "=== stage 4/4: local-annotate ===\n");
    rc = cmd_local_annotate(ln, local_argv);
    if (rc != 0) {
        fprintf(stderr, "ERROR: stage 4 (local-annotate) failed with exit code %d\n", rc);
        return rc;
    }

    fprintf(stderr, "all stages finished; results in %s\n", outdir);
    return 0;
}

/* ============================================================
 * main
 * ============================================================ */

int main(int argc, char **argv)
{
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    const char *cmd = argv[1];

    if (!strcmp(cmd, "-h") || !strcmp(cmd, "--help") || !strcmp(cmd, "help")) {
        print_usage(argv[0]);
        return 0;
    }

    if (!strcmp(cmd, "-V") || !strcmp(cmd, "--version") || !strcmp(cmd, "version")) {
        printf("rnacola-c %s\n", RNACOLA_VERSION);
        return 0;
    }

    int sub_argc = argc - 2;
    char **sub_argv = argv + 2;

    if (!strcmp(cmd, "check")) {
        return cmd_check(sub_argc, sub_argv);
    }

    if (!strcmp(cmd, "clscore")) {
        return run_clscore(argv[0], sub_argc, sub_argv);
    }

    if (!strcmp(cmd, "community")) {
        return cmd_community(sub_argc, sub_argv);
    }

    if (!strcmp(cmd, "go-annotate") || !strcmp(cmd, "go_annotate")) {
        return cmd_go_annotate(sub_argc, sub_argv);
    }

    if (!strcmp(cmd, "local-annotate") || !strcmp(cmd, "local_annotate")) {
        return cmd_local_annotate(sub_argc, sub_argv);
    }

    if (!strcmp(cmd, "run")) {
        return cmd_run(argv[0], sub_argc, sub_argv);
    }

    fprintf(stderr, "ERROR: unknown subcommand: %s\n\n", cmd);
    print_usage(argv[0]);
    return 2;
}
