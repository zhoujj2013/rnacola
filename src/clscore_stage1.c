/*
 * clscore_stage1.c -- embed clscore.c into rnacola-c as a compilation unit
 *
 * Approach: when compiling this file, rename clscore.c's main to clscore_main,
 * so it is no longer a program entry point but a normal function callable
 * directly from main.c. The benefit: no third copy of clscore.c to maintain;
 * the source file is still the one in the repository.
 *
 * Note: clscore.c has its own static functions such as die()/xmalloc()/read_line(),
 * which do not conflict with same-named functions in this project's src/common.c
 * (they are all static, each visible only within its own compilation unit).
 */

#define main clscore_main
#include "../clscore.c"
#undef main
