/*
 * clscore.h -- entry point for Stage 1 colocalization computation
 *
 * The implementation lives in clscore.c in the repository (compiled into
 * rnacola-c via clscore_stage1.c). Its main() is renamed to clscore_main at
 * compile time, so it can be called directly as a normal function; no separate
 * clscore executable is needed and no fork/exec either.
 */

#ifndef RNACOLA_CLSCORE_STAGE1_H
#define RNACOLA_CLSCORE_STAGE1_H

/*
 * Takes exactly the same arguments as the original clscore command line:
 * argv[0] is the program name (skipped), argv[1..argc-1] are clscore options.
 *
 * Returns an integer with process-exit-code semantics: 0 on success, non-zero on failure.
 * Note: internal errors call die(), which exits with 1 directly, matching standalone behavior.
 */
int clscore_main(int argc, char **argv);

#endif /* RNACOLA_CLSCORE_STAGE1_H */
