/*
 * go_stub.c -- go-annotate stub used when libcurl is unavailable
 *
 * When the Makefile cannot find curl.h / libcurl, it compiles this file so
 * rnacola-c still builds and the other subcommands work.
 * Calling go-annotate reports an error and explains how to fix it.
 */

#include "go.h"

#include <stdio.h>
#include <string.h>

int cmd_go_annotate(int argc, char **argv)
{
    for (int i = 0; i < argc; i++) {
        if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
            printf(
                "Usage: rnacola-c go-annotate [options]\n"
                "\n"
                "this build is not linked against libcurl, so go-annotate is unavailable.\n"
                "\n"
                "fix: install the libcurl development package and rebuild, e.g.\n"
                "  sudo yum install libcurl-devel        # CentOS / RHEL\n"
                "  sudo apt install libcurl4-openssl-dev # Debian / Ubuntu\n"
                "  make CURL_PREFIX=/usr                 # or point at an existing prefix\n"
                "  make info                             # confirm HAVE_CURL is yes\n"
            );
            return 0;
        }
    }

    fprintf(stderr,
        "ERROR: this build is not linked against libcurl, so go-annotate is unavailable.\n"
        "       install the libcurl development package and rebuild:\n"
        "         sudo yum install libcurl-devel\n"
        "         sudo apt install libcurl4-openssl-dev\n"
        "       or use make CURL_PREFIX=<prefix> to point at an existing curl install.\n"
        "       the other subcommands (check / clscore / community / local-annotate) are unaffected.\n");
    return 2;
}
