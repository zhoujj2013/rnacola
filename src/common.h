/*
 * common.h -- shared utilities for the v4 C project
 *
 * Provides: memory allocation, fatal error exit, line reading, delimiter
 * splitting, string -> id mapping, directory creation. All of these are used
 * by the check / community / local-annotate subcommands.
 */

#ifndef RNACOLA_COMMON_H
#define RNACOLA_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <errno.h>

/* ---- Memory and errors ---- */

/* Allocate n bytes; exit on failure, never returns NULL. */
void *xmalloc(size_t n);

/* Allocate n * sz bytes, zero-filled. */
void *xcalloc(size_t n, size_t sz);

/* Reallocate; exit on failure. */
void *xrealloc(void *p, size_t n);

/* Duplicate a string. */
char *xstrdup(const char *s);

/* Print an error and exit (exit 1). */
void die(const char *msg);

/* ---- Line reading ---- */

/*
 * Read one line from f (without the newline) into *buf (growing it if needed).
 * Returns 1 when a line was read, 0 at EOF.
 * A trailing \r is stripped automatically, to handle CRLF files.
 */
int read_line(FILE *f, char **buf, size_t *cap);

/* ---- Delimiter splitting ---- */

/*
 * Split line in place by delim into fields; pointers are written to fields.
 * Supports double-quote wrapping ("" inside means a single ").
 * Returns the number of fields, at most max_fields.
 */
int split_delim(char *line, char **fields, int max_fields, char delim);

/* ---- String -> id mapping (open-addressing hash table) ---- */

typedef struct {
    char **names;     /* id -> name */
    size_t n;         /* number of entries */
    size_t cap;       /* capacity of names */
    size_t *slot;     /* hash slots, store id+1, 0 means empty */
    size_t slot_cap;  /* number of slots (power of 2) */
} StrMap;

void strmap_init(StrMap *m);

/* Get an id; append if absent. */
size_t strmap_get_or_add(StrMap *m, const char *name);

/* Lookup only; returns (size_t)-1 if not found. */
size_t strmap_find(const StrMap *m, const char *name);

void strmap_free(StrMap *m);

/* ---- Path utilities ---- */

/* Recursively create directories (existing ones are not an error). */
void mkdir_p(const char *path);

/* Create the parent directory of path. */
void mkdir_parent(const char *path);

/* Return the last component of a path (points into the original string). */
const char *path_basename(const char *p);

/* Get the file name without extension, written to out. */
void path_stem(const char *p, char *out, size_t out_cap);

/* ---- String utilities ---- */

/* Strip a UTF-8 BOM (in place). */
void strip_bom(char *s);

/* Trim leading/trailing whitespace (in place, returns the new start). */
char *trim(char *s);

#endif /* RNACOLA_COMMON_H */
