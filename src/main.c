/*
 * main.c -- entry point of the RNAcola v6 C project
 *
 * v6 keeps exactly one computation in C: Stage 1 colocalization.
 * Everything else (community detection, GO / localization annotation,
 * plotting) lives in the Python package, so this binary is deliberately
 * minimal -- there is nothing to keep in sync with the Python implementation
 * except clscore itself.
 *
 * Subcommands:
 *   clscore         Stage 1 gene-pair colocalization (built in)
 *
 * Compatibility aliases are accepted so that older call sites fail with a
 * clear message instead of a bare "unknown subcommand":
 *   check / community / go-annotate / local-annotate / run / autorun
 *
 * The Stage 1 core lives in clscore.c (verified, numpy RNG reproduced).
 * At compile time clscore_stage1.c renames its main() to clscore_main() and
 * compiles it into the same executable, so it is called here as a normal
 * function: no separate binary and no fork/exec subprocess.
 */

#include "clscore.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RNACOLA_VERSION "0.6.0-c"

/* ============================================================
 * Stage 1: call the built-in clscore directly
 * ============================================================ */

/*
 * clscore.c is compiled into rnacola-c via clscore_stage1.c (its main is
 * renamed to clscore_main), so it is called here as a plain function:
 *   - no extra binary to distribute;
 *   - no fork, saving a process creation and memory copy;
 *   - no PATH / same-directory lookup failures.
 *
 * The argument convention is unchanged: argv[0] is the program name,
 * argv[1..] are clscore options.
 */
static int run_clscore(const char *argv0, int argc, char **argv)
{
    char **args = (char **)malloc((size_t)(argc + 2) * sizeof(char *));
    if (!args) {
        fprintf(stderr, "ERROR: out of memory\n");
        return 1;
    }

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
        "RNAcola v%s -- Stage 1 gene co-localization (C implementation)\n"
        "\n"
        "Usage: %s <subcommand> [options]\n"
        "\n"
        "Subcommands:\n"
        "  clscore         Stage 1: gene-pair co-localization (built in)\n"
        "\n"
        "Everything else is implemented in Python:\n"
        "  rnacola check      inspect a zarr / TSV / CSV input\n"
        "  rnacola community  build the network, detect communities, annotate them\n"
        "  rnacola annotate   DAVID GO enrichment per community\n"
        "  rnacola autorun    run the whole pipeline\n"
        "  rnacola gui        web interface\n"
        "\n"
        "Options:\n"
        "  -h, --help      show this help\n"
        "  -V, --version   show the version\n"
        "\n"
        "Example:\n"
        "  %s clscore -i transcripts.csv -o pair.tsv \\\n"
        "        --tile-size 100 --max-radius 2.0 --n-permutations 100\n"
        "\n"
        "NOTE: this build writes tables only, with no plotting and no zarr input;\n"
        "      use `rnacola clscore` from the Python package for those.\n",
        RNACOLA_VERSION, prog, prog);
}

/* ============================================================
 * Removed subcommands: point the user at the Python CLI
 * ============================================================ */

static int report_python_only(const char *cmd)
{
    fprintf(stderr,
        "ERROR: `%s` is not part of the v6 C build.\n"
        "\n"
        "The v6 C binary only implements `clscore`. The other steps live in the\n"
        "Python package:\n"
        "  check           -> rnacola check\n"
        "  community       -> rnacola community   (network + Leiden)\n"
        "  local-annotate  -> rnacola community --gene-loc ...   (folded into community)\n"
        "  go-annotate     -> rnacola annotate    (DAVID GO enrichment, renamed)\n"
        "  annotate        -> rnacola annotate\n"
        "  run             -> rnacola autorun     (the pipeline, renamed)\n"
        "  autorun         -> rnacola autorun\n"
        "\n"
        "`rnacola clscore` already calls this binary automatically when it is\n"
        "available, so the Python CLI is the recommended entry point.\n",
        cmd);
    return 2;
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

    if (!strcmp(cmd, "clscore")) {
        return run_clscore(argv[0], sub_argc, sub_argv);
    }

    /* Explicit, helpful failures instead of a bare "unknown subcommand" */
    if (!strcmp(cmd, "check") ||
        !strcmp(cmd, "community") ||
        !strcmp(cmd, "go-annotate") || !strcmp(cmd, "go_annotate") ||
        !strcmp(cmd, "local-annotate") || !strcmp(cmd, "local_annotate") ||
        !strcmp(cmd, "run") || !strcmp(cmd, "autorun")) {
        return report_python_only(cmd);
    }

    fprintf(stderr, "ERROR: unknown subcommand: %s\n\n", cmd);
    print_usage(argv[0]);
    return 2;
}
