/*
 * common.c -- shared utility implementation for the v4 C project
 */

#define _POSIX_C_SOURCE 200809L

#include "common.h"

#include <sys/stat.h>
#include <sys/types.h>

#ifdef _WIN32
#  include <direct.h>
#  define MKDIR(p) _mkdir(p)
#else
#  define MKDIR(p) mkdir((p), 0777)
#endif

/* ============================================================
 * Memory and errors
 * ============================================================ */

void die(const char *msg)
{
    fprintf(stderr, "ERROR: %s\n", msg);
    exit(1);
}

void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

void *xcalloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz ? sz : 1);
    if (!p) die("out of memory");
    return p;
}

void *xrealloc(void *p, size_t n)
{
    void *q = realloc(p, n ? n : 1);
    if (!q) die("out of memory");
    return q;
}

char *xstrdup(const char *s)
{
    size_t n = strlen(s) + 1;
    char *p = (char *)xmalloc(n);
    memcpy(p, s, n);
    return p;
}

/* ============================================================
 * Line reading
 * ============================================================ */

int read_line(FILE *f, char **buf, size_t *cap)
{
    if (*buf == NULL) {
        *cap = 1 << 16;
        *buf = (char *)xmalloc(*cap);
    }

    size_t len = 0;
    int c;
    while ((c = fgetc(f)) != EOF) {
        if (len + 2 > *cap) {
            *cap *= 2;
            *buf = (char *)xrealloc(*buf, *cap);
        }
        if (c == '\n') break;
        (*buf)[len++] = (char)c;
    }

    if (c == EOF && len == 0) return 0;

    (*buf)[len] = '\0';
    if (len > 0 && (*buf)[len - 1] == '\r') (*buf)[--len] = '\0';
    return 1;
}

/* ============================================================
 * Delimiter splitting
 * ============================================================ */

int split_delim(char *line, char **fields, int max_fields, char delim)
{
    int n = 0;
    char *p = line;

    while (n < max_fields) {
        char *start;

        if (*p == '"') {
            /* Quoted field: "" inside stands for one quote */
            p++;
            start = p;
            char *w = p;
            while (*p) {
                if (*p == '"') {
                    if (*(p + 1) == '"') {
                        *w++ = '"';
                        p += 2;
                    } else {
                        p++;
                        break;
                    }
                } else {
                    *w++ = *p++;
                }
            }
            *w = '\0';
            fields[n++] = start;
            if (*p == delim) { p++; continue; }
            break;
        }

        start = p;
        while (*p && *p != delim) p++;
        if (*p == delim) {
            *p = '\0';
            p++;
            fields[n++] = start;
            continue;
        }
        fields[n++] = start;
        break;
    }

    return n;
}

/* ============================================================
 * String -> id mapping
 * ============================================================ */

static uint64_t hash_str(const char *s)
{
    uint64_t h = 1469598103934665603ULL;
    while (*s) {
        h ^= (unsigned char)(*s++);
        h *= 1099511628211ULL;
    }
    return h;
}

void strmap_init(StrMap *m)
{
    m->names = NULL;
    m->n = 0;
    m->cap = 0;
    m->slot_cap = 1024;
    m->slot = (size_t *)xcalloc(m->slot_cap, sizeof(size_t));
}

static void strmap_rehash(StrMap *m, size_t new_cap)
{
    size_t *old = m->slot;
    size_t old_cap = m->slot_cap;

    m->slot = (size_t *)xcalloc(new_cap, sizeof(size_t));
    m->slot_cap = new_cap;

    for (size_t i = 0; i < old_cap; i++) {
        if (old[i] == 0) continue;
        size_t idx = old[i] - 1;
        size_t pos = (size_t)(hash_str(m->names[idx]) & (new_cap - 1));
        while (m->slot[pos] != 0) pos = (pos + 1) & (new_cap - 1);
        m->slot[pos] = idx + 1;
    }

    free(old);
}

size_t strmap_get_or_add(StrMap *m, const char *name)
{
    if ((m->n + 1) * 2 > m->slot_cap) strmap_rehash(m, m->slot_cap * 2);

    size_t pos = (size_t)(hash_str(name) & (m->slot_cap - 1));
    while (m->slot[pos] != 0) {
        size_t idx = m->slot[pos] - 1;
        if (strcmp(m->names[idx], name) == 0) return idx;
        pos = (pos + 1) & (m->slot_cap - 1);
    }

    if (m->n == m->cap) {
        m->cap = m->cap ? m->cap * 2 : 256;
        m->names = (char **)xrealloc(m->names, m->cap * sizeof(char *));
    }

    m->names[m->n] = xstrdup(name);
    m->slot[pos] = m->n + 1;
    return m->n++;
}

size_t strmap_find(const StrMap *m, const char *name)
{
    if (m->slot_cap == 0) return (size_t)-1;

    size_t pos = (size_t)(hash_str(name) & (m->slot_cap - 1));
    while (m->slot[pos] != 0) {
        size_t idx = m->slot[pos] - 1;
        if (strcmp(m->names[idx], name) == 0) return idx;
        pos = (pos + 1) & (m->slot_cap - 1);
    }

    return (size_t)-1;
}

void strmap_free(StrMap *m)
{
    if (!m) return;
    for (size_t i = 0; i < m->n; i++) free(m->names[i]);
    free(m->names);
    free(m->slot);
    m->names = NULL;
    m->slot = NULL;
    m->n = m->cap = m->slot_cap = 0;
}

/* ============================================================
 * Path utilities
 * ============================================================ */

void mkdir_p(const char *path)
{
    if (!path || !*path) return;

    char *tmp = xstrdup(path);
    size_t len = strlen(tmp);

    /* Strip trailing slashes */
    while (len > 1 && (tmp[len - 1] == '/' || tmp[len - 1] == '\\')) {
        tmp[--len] = '\0';
    }

    for (char *p = tmp + 1; *p; p++) {
        if (*p == '/' || *p == '\\') {
            char saved = *p;
            *p = '\0';
            MKDIR(tmp);
            *p = saved;
        }
    }

    MKDIR(tmp);
    free(tmp);
}

void mkdir_parent(const char *path)
{
    const char *s1 = strrchr(path, '/');
    const char *s2 = strrchr(path, '\\');
    const char *s = s1;
    if (s2 && (!s || s2 > s)) s = s2;

    if (!s) return;

    size_t len = (size_t)(s - path);
    if (len == 0) return;

    char *parent = (char *)xmalloc(len + 1);
    memcpy(parent, path, len);
    parent[len] = '\0';
    mkdir_p(parent);
    free(parent);
}

const char *path_basename(const char *p)
{
    const char *s1 = strrchr(p, '/');
    const char *s2 = strrchr(p, '\\');
    const char *s = s1;
    if (s2 && (!s || s2 > s)) s = s2;
    return s ? s + 1 : p;
}

void path_stem(const char *p, char *out, size_t out_cap)
{
    const char *base = path_basename(p);
    size_t n = strlen(base);
    if (n >= out_cap) n = out_cap - 1;
    memcpy(out, base, n);
    out[n] = '\0';

    char *dot = strrchr(out, '.');
    if (dot) *dot = '\0';
}

/* ============================================================
 * String utilities
 * ============================================================ */

void strip_bom(char *s)
{
    if ((unsigned char)s[0] == 0xEF &&
        (unsigned char)s[1] == 0xBB &&
        (unsigned char)s[2] == 0xBF) {
        memmove(s, s + 3, strlen(s + 3) + 1);
    }
}

char *trim(char *s)
{
    while (*s == ' ' || *s == '\t' || *s == '\r' || *s == '\n') s++;

    size_t len = strlen(s);
    while (len > 0) {
        char c = s[len - 1];
        if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
            s[--len] = '\0';
        } else {
            break;
        }
    }

    return s;
}
