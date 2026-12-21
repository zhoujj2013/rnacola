/*
 * go.c -- go-annotate subcommand: DAVID GO functional enrichment on community genes
 *
 * Mirrors the Python `rnacola go-annotate`. Writes tables only, no bar plots.
 *
 * Flow:
 *   1. read communities.tsv or a plain gene list, filter by --community
 *   2. map gene names to ENSEMBL gene ids:
 *        - gene already ENSG-like -> use as-is (strip .version)
 *        - gene is a symbol     -> look up GTF gene_name -> gene_id (strip .version)
 *        - not found in GTF     -> drop the gene, do not submit
 *   3. call DAVID SOAP per community in turn:
 *        authenticate(email)
 *        addList(comma-separated ENSG, gene_id_type, list_name, 0)
 *        setCategories(categories)
 *        getChartReport(pval_threshold, min_gene_count)
 *      default pval=1.0 / minCount=1, i.e. **no filtering at all**, returning all matching entries in the category
 *   4. write all returned simpleChartRecord rows to CSV (no summary table)
 *
 * Output:
 *   outdir/go/community_<id>_go.csv   13 columns + neg_log10_benjamini
 *
 * Note: go_summary.tsv is no longer produced. Per-community gene count, mapped count, dropped genes,
 * term count and failure reason are all printed to stderr; read the CSVs under the go directory for summaries.
 *
 * Networking: libcurl sends SOAP 1.1 requests directly.
 * Not linking suds/zeep etc. because the C side only needs 4 fixed operations and
 * the envelopes are static templates; no need for a full SOAP stack.
 */

/* strtok_r / strcasecmp / getpid need POSIX declarations */
#ifndef _WIN32
#  define _POSIX_C_SOURCE 200809L
#endif

#include "go.h"

#include "common.h"

#include <curl/curl.h>
#include <ctype.h>
#include <strings.h>
#include <sys/stat.h>
#include <time.h>

#ifndef _WIN32
#  include <unistd.h>
#endif

/* ============================================================
 * Constants
 * ============================================================ */

#define DAVID_ENDPOINT \
    "https://davidbioinformatics.nih.gov/webservice/services/" \
    "DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint"

#define DAVID_NS "http://service.session.sample"

/*
 * Gene name -> ENSEMBL gene id mapping source: GTF annotation file (required, via --gtf).
 *
 * Only gene lines (column 3 == "gene") are used; from the column 9 attributes take
 *   gene_id "ENSG00000290825.2";  gene_name "DDX11L16";
 * gene_id has its version stripped (ENSG00000290825.2 -> ENSG00000290825).
 */

/* Legacy symbol->ENSG table (ENSG00000223972.5"DDX11L1); can still be given with --ensg-map */
#define DEFAULT_ENSG_MAP "/mnt/dfc_data2/project/linyusen/database/02_hg/hg38/ensg_gene"

/* simpleChartRecord fields, in the same order as the CSV columns */
static const char *CHART_FIELDS[] = {
    "categoryName", "termName", "listHits", "percent", "ease", "geneIds",
    "listTotals", "popHits", "popTotals", "foldEnrichment",
    "bonferroni", "benjamini", "afdr", NULL
};
#define N_CHART_FIELDS 13

/* ============================================================
 * Dynamic string buffer
 * ============================================================ */

typedef struct {
    char *data;
    size_t len;
    size_t cap;
} Buf;

static void buf_init(Buf *b)
{
    b->data = NULL;
    b->len = 0;
    b->cap = 0;
}

static void buf_append(Buf *b, const char *s, size_t n)
{
    if (b->len + n + 1 > b->cap) {
        size_t cap = b->cap ? b->cap : 4096;
        while (cap < b->len + n + 1) cap *= 2;
        b->data = (char *)xrealloc(b->data, cap);
        b->cap = cap;
    }
    memcpy(b->data + b->len, s, n);
    b->len += n;
    b->data[b->len] = '\0';
}

static void buf_puts(Buf *b, const char *s)
{
    buf_append(b, s, strlen(s));
}

static void buf_free(Buf *b)
{
    free(b->data);
    buf_init(b);
}

/* ============================================================
 * XML escaping and unescaping
 * ============================================================ */

/* Escape XML special characters in s and append to b */
static void xml_escape_append(Buf *b, const char *s)
{
    for (const char *p = s; *p; p++) {
        switch (*p) {
        case '&':  buf_puts(b, "&amp;");  break;
        case '<':  buf_puts(b, "&lt;");   break;
        case '>':  buf_puts(b, "&gt;");   break;
        case '"':  buf_puts(b, "&quot;"); break;
        case '\'': buf_puts(b, "&apos;"); break;
        default:   buf_append(b, p, 1);   break;
        }
    }
}

/* Unescape a piece of escaped text, writing to a newly allocated string */
static char *xml_unescape(const char *s, size_t n)
{
    char *out = (char *)xmalloc(n + 1);
    size_t oi = 0;

    for (size_t i = 0; i < n; ) {
        if (s[i] != '&') { out[oi++] = s[i++]; continue; }

        /* Try to match a known entity */
        if (n - i >= 5 && !strncmp(s + i, "&amp;", 5))       { out[oi++] = '&';  i += 5; continue; }
        if (n - i >= 4 && !strncmp(s + i, "&lt;", 4))        { out[oi++] = '<';  i += 4; continue; }
        if (n - i >= 4 && !strncmp(s + i, "&gt;", 4))        { out[oi++] = '>';  i += 4; continue; }
        if (n - i >= 6 && !strncmp(s + i, "&quot;", 6))      { out[oi++] = '"';  i += 6; continue; }
        if (n - i >= 6 && !strncmp(s + i, "&apos;", 6))      { out[oi++] = '\''; i += 6; continue; }

        /* &#NN; or &#xHH; */
        if (n - i >= 4 && s[i + 1] == '#') {
            size_t j = i + 2;
            int hex = 0;
            if (j < n && (s[j] == 'x' || s[j] == 'X')) { hex = 1; j++; }
            long cp = 0;
            size_t start = j;
            while (j < n && s[j] != ';') {
                char c = s[j];
                if (hex) {
                    if (c >= '0' && c <= '9') cp = cp * 16 + (c - '0');
                    else if (c >= 'a' && c <= 'f') cp = cp * 16 + (c - 'a' + 10);
                    else if (c >= 'A' && c <= 'F') cp = cp * 16 + (c - 'A' + 10);
                    else break;
                } else {
                    if (c >= '0' && c <= '9') cp = cp * 10 + (c - '0');
                    else break;
                }
                j++;
            }
            if (j < n && s[j] == ';' && j > start && cp > 0 && cp < 0x80) {
                out[oi++] = (char)cp;
                i = j + 1;
                continue;
            }
        }

        /* Unknown entity: keep as-is */
        out[oi++] = s[i++];
    }

    out[oi] = '\0';
    return out;
}

/* ============================================================
 * Minimal XML extraction
 *
 * DAVID response structure is fixed; all we need is "find the text content of a tag".
 * No general XML parser, avoiding a libxml2 dependency.
 * ============================================================ */

/*
 * Find the first element in xml whose local name is tag, unescape its inner text into *out.
 * Returns 1 on success, 0 if not found.
 *
 * Key: DAVID responses carry namespace prefixes, e.g.
 *   <ns:authenticateResponse><ns:return>true</ns:return></ns:authenticateResponse>
 *   <ax21:categoryName>GOTERM_CC_DIRECT</ax21:categoryName>
 * So we cannot just look for "<return"; compare by "local name after the last colon".
 * The prefix may be ns / ax21 / anything else, or absent.
 */
static int xml_find_text(const char *xml, const char *tag, char **out)
{
    size_t tag_len = strlen(tag);
    const char *p = xml;

    while ((p = strchr(p, '<')) != NULL) {
        p++;   /* skip '<' */

        /* Skip closing tags, comments and processing instructions */
        if (*p == '/' || *p == '!' || *p == '?') {
            p++;
            continue;
        }

        /* Parse "prefix:local" until whitespace or '>' or '/' */
        const char *name_start = p;
        const char *q = p;
        while (*q && *q != '>' && *q != '/' && *q != ' ' &&
               *q != '\t' && *q != '\r' && *q != '\n') {
            q++;
        }
        size_t name_len = (size_t)(q - name_start);

        /* local name = part after the last ':' */
        const char *local = name_start;
        size_t local_len = name_len;
        for (size_t i = 0; i < name_len; i++) {
            if (name_start[i] == ':') {
                local = name_start + i + 1;
                local_len = name_len - i - 1;
            }
        }

        if (local_len != tag_len || memcmp(local, tag, tag_len) != 0) {
            /* Not the target element; skip this opening tag */
            const char *gt = strchr(q, '>');
            if (!gt) return 0;
            p = gt + 1;
            continue;
        }

        /* Found the target element: locate the end of the opening tag */
        const char *gt = strchr(q, '>');
        if (!gt) return 0;

        /* Self-closing <x:return/> means empty value */
        if (gt[-1] == '/') {
            *out = xstrdup("");
            return 1;
        }

        const char *start = gt + 1;

        /*
         * Find the closing tag </prefix:local>. Prefix may differ (should match in theory);
         * match "</" + local name directly, ignoring the prefix.
         * end must point at "</" (s), otherwise "</ns:return" leaks into the content.
         */
        const char *s = start;
        const char *end = NULL;
        while ((s = strstr(s, "</")) != NULL) {
            const char *nm = s + 2;
            const char *nm_end = nm;
            while (*nm_end && *nm_end != '>' && *nm_end != ' ' &&
                   *nm_end != '\t' && *nm_end != '\r' && *nm_end != '\n') {
                nm_end++;
            }

            /* Take the local name after the last ':' */
            const char *lc = nm;
            size_t lc_len = (size_t)(nm_end - nm);
            for (size_t i = 0; i < lc_len; i++) {
                if (nm[i] == ':') {
                    lc = nm + i + 1;
                    lc_len = lc_len - i - 1;
                }
            }

            if (lc_len == tag_len && memcmp(lc, tag, tag_len) == 0) {
                end = s;          /* points at "</" */
                break;
            }
            s += 2;
        }

        if (!end) return 0;

        *out = xml_unescape(start, (size_t)(end - start));
        return 1;
    }
    return 0;
}

/*
 * Collect all <ns:return>...</ns:return> or <ax21:return .../> fragments in xml
 * into an array (each element is the complete XML fragment of one record).
 *
 * Each simpleChartRecord returned by DAVID is wrapped in <ns:return>;
 * inside are fields such as <ax21:categoryName>.
 */
typedef struct {
    char **items;
    size_t n;
    size_t cap;
} StrVec;

static void strvec_init(StrVec *v) { v->items = NULL; v->n = 0; v->cap = 0; }

static void strvec_push(StrVec *v, char *s)
{
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 64;
        v->items = (char **)xrealloc(v->items, v->cap * sizeof(char *));
    }
    v->items[v->n++] = s;
}

static void strvec_free(StrVec *v)
{
    for (size_t i = 0; i < v->n; i++) free(v->items[i]);
    free(v->items);
    strvec_init(v);
}

/*
 * Extract all record fragments from getChartReportResponse.
 *
 * Note: records may carry namespace prefixes (ax21:return, ns:return, etc.),
 * so locate by "find :return>", compatible with any prefix.
 */
static void extract_records(const char *xml, StrVec *out)
{
    const char *p = xml;

    for (;;) {
        /* Find the next ":return" */
        const char *hit = strstr(p, ":return");
        if (!hit) break;

        /* Skip false matches like "returnResponse": next char must be '>', whitespace or '/' */
        const char *after = hit + 7;
        if (*after != '>' && *after != ' ' && *after != '\t' &&
            *after != '\r' && *after != '\n' && *after != '/') {
            p = after;
            continue;
        }

        /* Locate the end of the opening tag */
        const char *gt = strchr(hit, '>');
        if (!gt) break;

        /* Self-closing <x:return xsi:nil="true"/> means empty record; skip */
        if (gt[-1] == '/') { p = gt + 1; continue; }

        const char *start = gt + 1;

        /* Find the matching closing tag </x:return>; prefix must match.
         * hit points at ":return"; scanning back to '<' gives the prefix start. */
        const char *colon = hit;
        while (colon > xml && colon[-1] != '<') colon--;
        /* colon now points at the start of "prefix:return" (just after '<') */
        size_t plen = (size_t)(hit - colon);

        char close[160];
        snprintf(close, sizeof(close), "</%.*s:return>", (int)plen, colon);
        const char *end = strstr(start, close);
        if (!end) { p = start; continue; }

        /* Keep only records with content (at least one field tag) */
        size_t len = (size_t)(end - start);
        if (len > 0) {
            char *rec = (char *)xmalloc(len + 1);
            memcpy(rec, start, len);
            rec[len] = '\0';
            strvec_push(out, rec);
        }

        p = end + strlen(close);
    }
}

/* ============================================================
 * HTTP (libcurl)
 * ============================================================ */

static size_t curl_write_cb(char *ptr, size_t size, size_t nmemb, void *userdata)
{
    Buf *b = (Buf *)userdata;
    buf_append(b, ptr, size * nmemb);
    return size * nmemb;
}

/* A persistent curl handle + cookie file (DAVID keeps the session via JSESSIONID) */
typedef struct {
    CURL *curl;
    char cookie_file[512];
} DavidClient;

static int david_client_init(DavidClient *dc)
{
    if (curl_global_init(CURL_GLOBAL_DEFAULT) != 0) {
        fprintf(stderr, "ERROR: curl_global_init failed\n");
        return 0;
    }

    dc->curl = curl_easy_init();
    if (!dc->curl) {
        fprintf(stderr, "ERROR: curl_easy_init failed\n");
        return 0;
    }

    /*
     * Cookie file in the temp directory: DAVID authenticate issues a JSESSIONID,
     * and subsequent addList / setCategories / getChartReport must share the same session,
     * otherwise each opens a new session and the gene list is missing.
     */
    const char *tmpdir = getenv("TMPDIR");
    if (!tmpdir || !*tmpdir) tmpdir = "/tmp";
    snprintf(dc->cookie_file, sizeof(dc->cookie_file),
             "%s/rnacola_david_%ld.txt", tmpdir, (long)getpid());

    curl_easy_setopt(dc->curl, CURLOPT_COOKIEFILE, dc->cookie_file);
    curl_easy_setopt(dc->curl, CURLOPT_COOKIEJAR, dc->cookie_file);
    curl_easy_setopt(dc->curl, CURLOPT_URL, DAVID_ENDPOINT);
    curl_easy_setopt(dc->curl, CURLOPT_WRITEFUNCTION, curl_write_cb);
    curl_easy_setopt(dc->curl, CURLOPT_NOSIGNAL, 1L);
    curl_easy_setopt(dc->curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(dc->curl, CURLOPT_SSL_VERIFYPEER, 1L);
    curl_easy_setopt(dc->curl, CURLOPT_SSL_VERIFYHOST, 2L);

    return 1;
}

static void david_client_free(DavidClient *dc)
{
    if (dc->curl) curl_easy_cleanup(dc->curl);
    dc->curl = NULL;
    /* Delete the cookie file */
    if (dc->cookie_file[0]) remove(dc->cookie_file);
    curl_global_cleanup();
}

/*
 * Send one SOAP 1.1 request.
 * op      -- operation name (authenticate / addList / ...)
 * inner   -- already-assembled parameter XML (without the <ns:op> wrapper)
 * timeout -- seconds
 * Returns the response body (caller frees); NULL on failure.
 */
static char *david_call(DavidClient *dc, const char *op, const char *inner,
                        long timeout, int verbose)
{
    Buf body;
    buf_init(&body);

    buf_puts(&body, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
    buf_puts(&body, "<soapenv:Envelope xmlns:soapenv=\"http://schemas.xmlsoap.org/soap/envelope/\"");
    buf_puts(&body, " xmlns:ns=\"" DAVID_NS "\">");
    buf_puts(&body, "<soapenv:Header/><soapenv:Body><ns:");
    buf_puts(&body, op);
    buf_puts(&body, ">");
    buf_puts(&body, inner);
    buf_puts(&body, "</ns:");
    buf_puts(&body, op);
    buf_puts(&body, "></soapenv:Body></soapenv:Envelope>");

    char soap_action[128];
    snprintf(soap_action, sizeof(soap_action), "SOAPAction: urn:%s", op);

    struct curl_slist *headers = NULL;
    headers = curl_slist_append(headers, "Content-Type: text/xml; charset=UTF-8");
    headers = curl_slist_append(headers, soap_action);

    Buf resp;
    buf_init(&resp);

    curl_easy_setopt(dc->curl, CURLOPT_POST, 1L);
    curl_easy_setopt(dc->curl, CURLOPT_POSTFIELDS, body.data);
    curl_easy_setopt(dc->curl, CURLOPT_POSTFIELDSIZE, (long)body.len);
    curl_easy_setopt(dc->curl, CURLOPT_HTTPHEADER, headers);
    curl_easy_setopt(dc->curl, CURLOPT_WRITEDATA, &resp);
    curl_easy_setopt(dc->curl, CURLOPT_TIMEOUT, timeout);

    if (verbose) {
        curl_easy_setopt(dc->curl, CURLOPT_VERBOSE, 1L);
    } else {
        curl_easy_setopt(dc->curl, CURLOPT_VERBOSE, 0L);
    }

    CURLcode rc = curl_easy_perform(dc->curl);

    curl_slist_free_all(headers);
    buf_free(&body);

    if (rc != CURLE_OK) {
        fprintf(stderr, "ERROR: DAVID request failed (%s): %s\n",
                op, curl_easy_strerror(rc));
        buf_free(&resp);
        return NULL;
    }

    long http_code = 0;
    curl_easy_getinfo(dc->curl, CURLINFO_RESPONSE_CODE, &http_code);
    if (http_code != 200) {
        fprintf(stderr, "ERROR: DAVID returned HTTP %ld (%s)\n", http_code, op);
        buf_free(&resp);
        return NULL;
    }

    /* "Steal" the response */
    char *out = resp.data;
    resp.data = NULL;
    buf_free(&resp);
    if (!out) out = xstrdup("");
    return out;
}

/* ============================================================
 * Reading communities / gene lists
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

static void commlist_init(CommList *c) { c->items = NULL; c->n = 0; c->cap = 0; }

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
    commlist_init(c);
}

/* Read communities.tsv (two columns: community, gene) */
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

    char *hdr[16];
    int nh = split_delim(line, hdr, 16, '\t');

    int ci = -1, gi = -1;
    for (int i = 0; i < nh; i++) {
        char *name = trim(hdr[i]);
        if (!strcmp(name, "community")) ci = i;
        else if (!strcmp(name, "gene")) gi = i;
    }

    if (ci < 0 || gi < 0) {
        fprintf(stderr,
            "ERROR: communities file is missing column(s): %s; actual header: ",
            ci < 0 ? (gi < 0 ? "community, gene" : "community") : "gene");
        for (int i = 0; i < nh; i++) fprintf(stderr, "%s%s", i ? ", " : "", hdr[i]);
        fprintf(stderr, "\n");
        fclose(f);
        free(line);
        return 0;
    }

    while (read_line(f, &line, &cap)) {
        char *fields[16];
        int nf = split_delim(line, fields, 16, '\t');
        if (nf <= ci || nf <= gi) continue;

        char *raw_id = trim(fields[ci]);
        char *gene = trim(fields[gi]);
        if (!*raw_id || !*gene) continue;

        commlist_push(out, (int32_t)atoi(raw_id), gene);
    }

    fclose(f);
    free(line);
    return 1;
}

/* Read a one-gene-per-line plain text list (skip blank lines and # comments) */
static int read_gene_list(const char *path, CommList *out)
{
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: gene list does not exist: %s\n", path);
        return 0;
    }

    char *line = NULL;
    size_t cap = 0;

    while (read_line(f, &line, &cap)) {
        char *g = trim(line);
        if (!*g || *g == '#') continue;
        commlist_push(out, 0, g);
    }

    fclose(f);
    free(line);
    return 1;
}

/* ============================================================
 * ENSG mapping table
 *
 * Each ensg_gene line looks like ENSG00000223972.5"DDX11L1
 * Strip the version (after "."), building the symbol -> ENSG mapping.
 * ============================================================ */

/* ---- Dedicated symbol -> ENSG map (keys and values are strings) ---- */

typedef struct {
    char **keys;
    char **vals;
    size_t n;
    size_t cap;
    size_t *slot;      /* stores idx+1 */
    size_t slot_cap;
} Str2Str;

static uint64_t s2s_hash(const char *s)
{
    uint64_t h = 1469598103934665603ULL;   /* FNV-1a */
    for (const unsigned char *p = (const unsigned char *)s; *p; p++) {
        h ^= (uint64_t)*p;
        h *= 1099511628211ULL;
    }
    return h;
}

static void s2s_init(Str2Str *m)
{
    m->keys = NULL;
    m->vals = NULL;
    m->n = 0;
    m->cap = 0;
    m->slot_cap = 4096;
    m->slot = (size_t *)xcalloc(m->slot_cap, sizeof(size_t));
}

static void s2s_rehash(Str2Str *m)
{
    size_t new_cap = m->slot_cap * 2;
    size_t *ns = (size_t *)xcalloc(new_cap, sizeof(size_t));
    for (size_t i = 0; i < m->slot_cap; i++) {
        if (!m->slot[i]) continue;
        size_t idx = m->slot[i] - 1;
        size_t pos = (size_t)(s2s_hash(m->keys[idx]) & (new_cap - 1));
        while (ns[pos]) pos = (pos + 1) & (new_cap - 1);
        ns[pos] = idx + 1;
    }
    free(m->slot);
    m->slot = ns;
    m->slot_cap = new_cap;
}

static void s2s_put(Str2Str *m, const char *key, const char *val)
{
    if ((m->n + 1) * 2 > m->slot_cap) s2s_rehash(m);

    size_t pos = (size_t)(s2s_hash(key) & (m->slot_cap - 1));
    while (m->slot[pos]) {
        size_t idx = m->slot[pos] - 1;
        if (!strcmp(m->keys[idx], key)) {
            free(m->vals[idx]);
            m->vals[idx] = xstrdup(val);
            return;
        }
        pos = (pos + 1) & (m->slot_cap - 1);
    }

    if (m->n == m->cap) {
        m->cap = m->cap ? m->cap * 2 : 1024;
        m->keys = (char **)xrealloc(m->keys, m->cap * sizeof(char *));
        m->vals = (char **)xrealloc(m->vals, m->cap * sizeof(char *));
    }

    m->keys[m->n] = xstrdup(key);
    m->vals[m->n] = xstrdup(val);
    m->slot[pos] = m->n + 1;
    m->n++;
}

static const char *s2s_get(const Str2Str *m, const char *key)
{
    if (!m->slot_cap) return NULL;
    size_t pos = (size_t)(s2s_hash(key) & (m->slot_cap - 1));
    while (m->slot[pos]) {
        size_t idx = m->slot[pos] - 1;
        if (!strcmp(m->keys[idx], key)) return m->vals[idx];
        pos = (pos + 1) & (m->slot_cap - 1);
    }
    return NULL;
}

static void s2s_free(Str2Str *m)
{
    for (size_t i = 0; i < m->n; i++) { free(m->keys[i]); free(m->vals[i]); }
    free(m->keys);
    free(m->vals);
    free(m->slot);
}

/* Check whether a string is already an ENSEMBL gene id:
 *   starts with ENSG + at least 11 digits, optionally with .version.
 * Examples: ENSG00000290825, ENSG00000290825.2 both count; ENSMUSG... does not (human GTF). */
static int is_ensg_id(const char *s)
{
    if (!s || strncmp(s, "ENSG", 4) != 0) return 0;

    int digits = 0;
    const char *p = s + 4;
    while (*p >= '0' && *p <= '9') { digits++; p++; }

    if (digits < 11) return 0;

    /* Only .version digits or end of string may follow */
    if (*p == '\0') return 1;
    if (*p != '.') return 0;
    p++;
    if (!*p) return 1;
    while (*p >= '0' && *p <= '9') p++;
    return *p == '\0';
}

/* Read ensg_gene into Str2Str (symbol -> ENSG) */
static int load_ensg_simple(const char *path, Str2Str *out)
{
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: ENSG mapping file does not exist: %s\n", path);
        return 0;
    }

    char *line = NULL;
    size_t cap = 0;
    long n = 0;

    while (read_line(f, &line, &cap)) {
        char *quote = strchr(line, '"');
        if (!quote) continue;
        *quote = '\0';

        char *ensg = trim(line);
        char *gene = trim(quote + 1);
        if (!*ensg || !*gene) continue;

        char *dot = strchr(ensg, '.');
        if (dot) *dot = '\0';

        s2s_put(out, gene, ensg);
        n++;
    }

    fclose(f);
    free(line);

    fprintf(stderr, "[go] ENSG mapping table loaded: %ld records (%s)\n", n, path);
    return 1;
}

/* ============================================================
 * Build symbol -> ENSG mapping from a GTF
 *
 * GTF line format (9 TAB-separated columns):
 *   chr1  HAVANA  gene  11121  24894  .  +  .  gene_id "ENSG00000290825.2"; gene_name "DDX11L16"; ...
 *
 * Only lines with column 3 == "gene" (one per gene, avoiding transcript/exon duplicates).
 * Extract gene_id / gene_name / gene_type from column 9 attributes; strip gene_id version.
 *
 * The same gene_name may map to multiple gene_ids in a GTF (e.g. SERHL is both
 * lncRNA ENSG00000293485 and pseudogene ENSG00000172250). Tie-break rule:
 *   prefer protein_coding, otherwise keep the first seen -- closer to DAVID annotation coverage.
 * ============================================================ */

/* Find key "value" in a GTF attribute string; copy value into out (without quotes).
 * Returns 1 on success. key must be bounded by ';' or start-of-line/whitespace, avoiding xxx_gene_id. */
static int gtf_attr(const char *attrs, const char *key, char *out, size_t out_cap)
{
    size_t klen = strlen(key);

    const char *p = attrs;
    while ((p = strstr(p, key)) != NULL) {
        /* Boundary check: previous char must be whitespace or start of line */
        if (p != attrs) {
            char prev = p[-1];
            if (prev != ' ' && prev != '\t' && prev != ';') { p += klen; continue; }
        }

        /* Whitespace follows (spaces may appear between key and ") */
        const char *q = p + klen;
        while (*q == ' ' || *q == '\t') q++;
        if (*q != '"') { p += klen; continue; }
        q++;

        const char *end = strchr(q, '"');
        if (!end) return 0;

        size_t len = (size_t)(end - q);
        if (len >= out_cap) len = out_cap - 1;
        memcpy(out, q, len);
        out[len] = '\0';
        return 1;
    }
    return 0;
}

/* Process one GTF gene line, writing gene_name -> gene_id into out.
 * pc_flags records whether the currently selected entry is protein_coding, for tie-breaking.
 * Returns 1 when this is a valid gene line. */
static int gtf_handle_gene_line(const char *line, Str2Str *out, Str2Str *pc_flags,
                                int *n_mapped)
{
    /* Column 3 must be gene */
    const char *p = line;
    int col = 0;
    const char *col3 = NULL;
    while (*p) {
        if (*p == '\t') {
            col++;
            if (col == 2) { col3 = p + 1; break; }
        }
        p++;
    }
    if (!col3 || strncmp(col3, "gene\t", 5) != 0) return 0;

    /* Column 9: after the 8th TAB */
    const char *attrs = NULL;
    int tabs = 0;
    for (p = line; *p; p++) {
        if (*p == '\t') {
            tabs++;
            if (tabs == 8) { attrs = p + 1; break; }
        }
    }
    if (!attrs) return 0;

    char gene_id[64], gene_name[128], gene_type[64];
    if (!gtf_attr(attrs, "gene_id", gene_id, sizeof(gene_id))) return 0;
    if (!gtf_attr(attrs, "gene_name", gene_name, sizeof(gene_name))) return 0;
    if (!gene_id[0] || !gene_name[0]) return 0;
    if (!gtf_attr(attrs, "gene_type", gene_type, sizeof(gene_type))) gene_type[0] = '\0';

    /* Strip the version: ENSG00000290825.2 -> ENSG00000290825 */
    char *dot = strchr(gene_id, '.');
    if (dot) *dot = '\0';

    int is_pc = (strcmp(gene_type, "protein_coding") == 0);

    /*
     * Tie-breaking for multiple gene_ids per name (GTF SERHL is both lncRNA and pseudogene):
     *   - no mapping yet         -> write it
     *   - existing is protein_coding -> do not replace
     *   - old is not pc and new is  -> replace with pc
     */
    const char *existing = s2s_get(out, gene_name);
    if (!existing) {
        s2s_put(out, gene_name, gene_id);
        s2s_put(pc_flags, gene_name, is_pc ? "1" : "0");
        (*n_mapped)++;
        return 1;
    }

    const char *old_flag = s2s_get(pc_flags, gene_name);
    int old_is_pc = (old_flag && old_flag[0] == '1');

    if (is_pc && !old_is_pc) {
        s2s_put(out, gene_name, gene_id);
        s2s_put(pc_flags, gene_name, "1");
    }

    return 1;
}

static int load_gtf(const char *path, Str2Str *out)
{
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: GTF file does not exist: %s\n", path);
        return 0;
    }

    Str2Str pc_flags;
    s2s_init(&pc_flags);

    /*
     * The GTF is several GB; per-character fgetc is too slow.
     * Use a large buffered read + manual line splitting, an order of magnitude faster than read_line.
     */
    enum { CHUNK = 1 << 20 };
    char *chunk = (char *)xmalloc(CHUNK + 1);
    char *line = (char *)xmalloc(1 << 16);
    size_t line_cap = 1 << 16;
    size_t line_len = 0;

    long n_lines = 0, n_genes = 0;
    int n_mapped = 0;
    size_t got;

    while ((got = fread(chunk, 1, CHUNK, f)) > 0) {
        size_t pos = 0;
        while (pos < got) {
            char *nl = (char *)memchr(chunk + pos, '\n', got - pos);
            size_t seg_len = nl ? (size_t)(nl - (chunk + pos)) : (got - pos);

            /* Accumulate into the line buffer */
            if (line_len + seg_len + 1 > line_cap) {
                while (line_len + seg_len + 1 > line_cap) line_cap *= 2;
                line = (char *)xrealloc(line, line_cap);
            }
            memcpy(line + line_len, chunk + pos, seg_len);
            line_len += seg_len;

            if (nl) {
                /* Complete line */
                line[line_len] = '\0';
                if (line_len > 0 && line[line_len - 1] == '\r')
                    line[--line_len] = '\0';

                n_lines++;

                if (gtf_handle_gene_line(line, out, &pc_flags, &n_mapped)) n_genes++;

                line_len = 0;
                pos = (size_t)(nl - chunk) + 1;
            } else {
                /* Line split across chunk boundary; continue next time */
                pos = got;
            }
        }
    }

    free(chunk);
    free(line);
    fclose(f);
    s2s_free(&pc_flags);

    fprintf(stderr,
        "[go] GTF mapping table loaded: %d records (%ld lines, %ld gene lines) (%s)\n",
        n_mapped, n_lines, n_genes, path);
    return 1;
}

/* ============================================================
 * CSV writing
 * ============================================================ */

/* CSV field escaping: quote when it contains comma/quote/newline */
static void csv_field(FILE *out, const char *s)
{
    if (!s) { return; }

    int need_quote = 0;
    for (const char *p = s; *p; p++) {
        if (*p == ',' || *p == '"' || *p == '\n' || *p == '\r') { need_quote = 1; break; }
    }

    if (!need_quote) { fputs(s, out); return; }

    fputc('"', out);
    for (const char *p = s; *p; p++) {
        if (*p == '"') fputc('"', out);   /* "" escape */
        fputc(*p, out);
    }
    fputc('"', out);
}

/* Atomic write: write .tmp first, then rename */
static FILE *open_atomic(const char *path, char *tmp_out, size_t tmp_cap)
{
    snprintf(tmp_out, tmp_cap, "%s.tmp", path);
    return fopen(tmp_out, "wb");
}

static void commit_atomic(const char *path, const char *tmp)
{
    if (rename(tmp, path) != 0) {
        fprintf(stderr, "ERROR: cannot write %s\n", path);
    }
}

/* ============================================================
 * Main entry point
 * ============================================================ */

int cmd_go_annotate(int argc, char **argv)
{
    const char *communities_path = NULL;
    const char *gene_list_path = NULL;
    const char *outdir = NULL;
    const char *email = NULL;
    const char *gtf_path = NULL;        /* required unless --ensg-map is given */
    const char *ensg_map_path = NULL;   /* legacy table used only if explicitly given */
    const char *gene_id_type = "ENSEMBL_GENE_ID";
    const char *categories = "GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT";
    const char *selector = "all";
    /*
     * No filtering by default: pval=1.0 + minCount=1; DAVID returns all matching entries in the category.
     * The user explicitly asked: "GO analysis results need no filtering, keep everything".
     */
    double pval_threshold = 1.0;
    int min_gene_count = 1;
    long timeout = 120;
    int verbose = 0;

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-c") || !strcmp(a, "--communities")) {
            if (++i >= argc) die("--communities requires a path");
            communities_path = argv[i];
        } else if (!strcmp(a, "--gene-list")) {
            if (++i >= argc) die("--gene-list requires a path");
            gene_list_path = argv[i];
        } else if (!strcmp(a, "-o") || !strcmp(a, "--outdir")) {
            if (++i >= argc) die("--outdir requires a path");
            outdir = argv[i];
        } else if (!strcmp(a, "--email")) {
            if (++i >= argc) die("--email requires an address");
            email = argv[i];
        } else if (!strcmp(a, "--gtf")) {
            if (++i >= argc) die("--gtf requires a path");
            gtf_path = argv[i];
        } else if (!strcmp(a, "--ensg-map")) {
            if (++i >= argc) die("--ensg-map requires a path");
            ensg_map_path = argv[i];
        } else if (!strcmp(a, "--gene-id-type")) {
            if (++i >= argc) die("--gene-id-type requires a value");
            gene_id_type = argv[i];
        } else if (!strcmp(a, "--categories")) {
            if (++i >= argc) die("--categories requires a value");
            categories = argv[i];
        } else if (!strcmp(a, "--community")) {
            if (++i >= argc) die("--community requires a value");
            selector = argv[i];
        } else if (!strcmp(a, "--pval-threshold")) {
            if (++i >= argc) die("--pval-threshold requires a number");
            pval_threshold = atof(argv[i]);
        } else if (!strcmp(a, "--min-gene-count")) {
            if (++i >= argc) die("--min-gene-count requires an integer");
            min_gene_count = atoi(argv[i]);
        } else if (!strcmp(a, "--timeout")) {
            if (++i >= argc) die("--timeout requires an integer");
            timeout = atol(argv[i]);
        } else if (!strcmp(a, "-v") || !strcmp(a, "--verbose")) {
            verbose = 1;
        } else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            printf(
                "Usage: rnacola-c go-annotate [options]\n"
                "\n"
                "Input (one of):\n"
                "  -c, --communities FILE   communities.tsv (two columns: community, gene)\n"
                "  --gene-list FILE         plain text, one gene per line\n"
                "\n"
                "Required:\n"
                "  --email ADDR             DAVID-registered email (for authentication)\n"
                "  -o, --outdir DIR         output directory\n"
                "  --gtf FILE               gene name -> ENSEMBL id mapping source (GTF).\n"
                "                           Required unless --ensg-map is given.\n"
                "\n"
                "Optional:\n"
                "  --community SEL          communities to analyse: all or comma-separated ids (default all)\n"
                "  --ensg-map FILE          use the legacy symbol->ENSG table instead (ENSG...<TAB>SYMBOL);\n"
                "                           when given, --gtf is not needed\n"
                "  --gene-id-type TYPE      DAVID gene ID type (default ENSEMBL_GENE_ID)\n"
                "  --categories STR         DAVID categories (default: three GO DIRECT groups)\n"
                "  --pval-threshold F       DAVID p-value cutoff (default 1.0 = no filtering)\n"
                "  --min-gene-count N       minimum genes per term (default 1 = no filtering)\n"
                "  --timeout SEC            SOAP timeout in seconds (default 120)\n"
                "  -v, --verbose            print HTTP details\n"
                "\n"
                "Mapping rules:\n"
                "  if a gene in communities.tsv is a gene name (e.g. CD3D), look it up by\n"
                "  gene_name in the GTF to get its gene_id, then drop the version suffix\n  (ENSG00000290825.2 -> ENSG00000290825).\n"
                "  genes not found in the GTF are dropped and never sent to DAVID.\n"
                "  a gene already in ENSG form is used as-is (version suffix also dropped).\n"
                "\n"
                "Output:\n"
                "  OUTDIR/go/community_<id>_go.csv   GO table per community (all terms, no filtering)\n"
                "\n"
                "NOTE: no go_summary.tsv is written. Gene counts, mapped counts, dropped genes,\n"
                "      term counts and failure reasons are all printed to stderr.\n"
                "\n"
                "NOTE: the C build writes tables only, with no GO bar chart.\n"
            );
            return 0;
        } else {
            fprintf(stderr, "unknown option: %s\n", a);
            return 2;
        }
    }

    if (!email) {
        fprintf(stderr, "ERROR: go-annotate requires --email (a DAVID-registered address).\n");
        return 2;
    }
    if (!outdir) die("go-annotate requires -o / --outdir");
    if (!communities_path && !gene_list_path) {
        fprintf(stderr, "ERROR: one of --communities or --gene-list is required.\n");
        return 2;
    }
    if (!gtf_path && !ensg_map_path) {
        fprintf(stderr,
            "ERROR: --gtf is required (a GTF annotation file used to map gene names to\n"
            "       ENSEMBL gene ids), unless --ensg-map is given instead.\n");
        return 2;
    }

    /* ---- Read input ---- */

    CommList all;
    commlist_init(&all);

    if (communities_path) {
        if (!read_communities(communities_path, &all)) {
            commlist_free(&all);
            return 2;
        }
    } else {
        if (!read_gene_list(gene_list_path, &all)) {
            commlist_free(&all);
            return 2;
        }
    }

    if (all.n == 0) {
        fprintf(stderr, "ERROR: the input contains no gene.\n");
        commlist_free(&all);
        return 1;
    }

    /* ---- Filter by --community ---- */

    /* Collect community ids that appear */
    int32_t *ids = NULL;
    size_t n_ids = 0;
    for (size_t i = 0; i < all.n; i++) {
        int found = 0;
        for (size_t k = 0; k < n_ids; k++) {
            if (ids[k] == all.items[i].community) { found = 1; break; }
        }
        if (!found) {
            ids = (int32_t *)xrealloc(ids, (n_ids + 1) * sizeof(int32_t));
            ids[n_ids++] = all.items[i].community;
        }
    }

    /* Sort ascending (same as Python sorted(selected.items())) */
    for (size_t i = 1; i < n_ids; i++) {
        int32_t key = ids[i];
        size_t j = i;
        while (j > 0 && ids[j - 1] > key) { ids[j] = ids[j - 1]; j--; }
        ids[j] = key;
    }

    /* Filter by selector */
    int32_t *chosen = (int32_t *)xmalloc((n_ids ? n_ids : 1) * sizeof(int32_t));
    size_t n_chosen = 0;

    if (!strcasecmp(selector, "all")) {
        for (size_t i = 0; i < n_ids; i++) chosen[n_chosen++] = ids[i];
    } else {
        char *copy = xstrdup(selector);
        char *save = NULL;
        for (char *tok = strtok_r(copy, ",", &save); tok; tok = strtok_r(NULL, ",", &save)) {
            char *t = trim(tok);
            if (!*t) continue;

            char *end = NULL;
            long v = strtol(t, &end, 10);
            if (end == t || *end != '\0') {
                fprintf(stderr,
                    "ERROR: --community expects all or comma-separated integers, got: %s\n", t);
                free(copy);
                free(chosen);
                free(ids);
                commlist_free(&all);
                return 2;
            }

            int found = 0;
            for (size_t k = 0; k < n_ids; k++) {
                if (ids[k] == (int32_t)v) { found = 1; break; }
            }
            if (!found) {
                fprintf(stderr, "ERROR: no such community id: %ld; available ids: ", v);
                for (size_t k = 0; k < n_ids; k++)
                    fprintf(stderr, "%s%d", k ? ", " : "", ids[k]);
                fprintf(stderr, "\n");
                free(copy);
                free(chosen);
                free(ids);
                commlist_free(&all);
                return 2;
            }
            chosen[n_chosen++] = (int32_t)v;
        }
        free(copy);
    }

    free(ids);

    if (n_chosen == 0) {
        fprintf(stderr, "ERROR: no community to analyse.\n");
        free(chosen);
        commlist_free(&all);
        return 1;
    }

    /* ---- Load gene_name -> ENSEMBL id mapping ---- */

    Str2Str symbol_to_ensg;
    s2s_init(&symbol_to_ensg);

    if (ensg_map_path) {
        if (!load_ensg_simple(ensg_map_path, &symbol_to_ensg)) {
            free(chosen);
            commlist_free(&all);
            s2s_free(&symbol_to_ensg);
            return 2;
        }
    } else {
        fprintf(stderr, "[go] building the gene name -> ENSEMBL id map from the GTF (%s)...\n", gtf_path);
        if (!load_gtf(gtf_path, &symbol_to_ensg)) {
            free(chosen);
            commlist_free(&all);
            s2s_free(&symbol_to_ensg);
            return 2;
        }
    }

    /* ---- Prepare output directories ---- */

    mkdir_p(outdir);

    char go_dir[4096];
    snprintf(go_dir, sizeof(go_dir), "%s/go", outdir);
    mkdir_p(go_dir);

    /* ---- Per-community result stats (only for stderr reporting, not written to files) ---- */

    int n_failed = 0;
    int n_ok = 0;

    /* ---- DAVID client ---- */

    DavidClient dc;
    memset(&dc, 0, sizeof(dc));
    if (!david_client_init(&dc)) {
        free(chosen);
        commlist_free(&all);
        s2s_free(&symbol_to_ensg);
        return 2;
    }

    /* ---- Authentication ---- */

    fprintf(stderr, "[go] authenticating with DAVID (%s)...\n", email);
    {
        Buf inner;
        buf_init(&inner);
        buf_puts(&inner, "<args0>");
        xml_escape_append(&inner, email);
        buf_puts(&inner, "</args0>");

        char *resp = david_call(&dc, "authenticate", inner.data, timeout, verbose);
        buf_free(&inner);

        if (!resp) {
            david_client_free(&dc);
            free(chosen);
            commlist_free(&all);
            s2s_free(&symbol_to_ensg);
            return 2;
        }

        char *val = NULL;
        int ok = xml_find_text(resp, "return", &val);
        if (!ok || !val || strcmp(val, "true") != 0) {
            fprintf(stderr,
                "ERROR: DAVID authentication failed. Make sure the address is registered with DAVID and the service is reachable.\n");
            free(val);
            free(resp);
            david_client_free(&dc);
            free(chosen);
            commlist_free(&all);
            s2s_free(&symbol_to_ensg);
            return 2;
        }
        free(val);
        free(resp);
    }

    /* ---- Process community by community ---- */

    for (size_t ci = 0; ci < n_chosen; ci++) {
        int32_t cid = chosen[ci];

        /* Collect genes of this community (dedupe, keep first-seen order) */
        StrMap seen;
        strmap_init(&seen);
        char **genes = NULL;
        size_t n_genes = 0;

        for (size_t i = 0; i < all.n; i++) {
            if (all.items[i].community != cid) continue;
            const char *g = all.items[i].gene;
            if (strmap_find(&seen, g) != (size_t)-1) continue;
            strmap_get_or_add(&seen, g);

            genes = (char **)xrealloc(genes, (n_genes + 1) * sizeof(char *));
            genes[n_genes++] = xstrdup(g);
        }
        strmap_free(&seen);

        /*
         * gene -> ENSEMBL id.
         *
         * Two paths:
         *   1. gene is already ENSG-like (e.g. ENSG00000290825 or ENSG00000290825.2)
         *      -> use directly, strip the version
         *   2. gene is a symbol (e.g. CD3D)
         *      -> look up the GTF gene_name mapping; drop the gene if not found
         */
        StrVec ensg_list;
        strvec_init(&ensg_list);
        StrVec unmapped;
        strvec_init(&unmapped);

        for (size_t i = 0; i < n_genes; i++) {
            const char *g = genes[i];
            char buf[64];

            if (is_ensg_id(g)) {
                /* Already ENSG: strip version and use as-is */
                snprintf(buf, sizeof(buf), "%s", g);
                char *dot = strchr(buf, '.');
                if (dot) *dot = '\0';
                strvec_push(&ensg_list, xstrdup(buf));
                continue;
            }

            const char *ensg = s2s_get(&symbol_to_ensg, g);
            if (ensg && *ensg) {
                snprintf(buf, sizeof(buf), "%s", ensg);
                char *dot = strchr(buf, '.');
                if (dot) *dot = '\0';
                strvec_push(&ensg_list, xstrdup(buf));
            } else {
                /* Not found in GTF -> drop */
                strvec_push(&unmapped, xstrdup(g));
            }
        }

        fprintf(stderr,
            "[go] community %d: %zu genes, %zu mapped, %zu dropped\n",
            cid, n_genes, ensg_list.n, unmapped.n);

        if (unmapped.n > 0) {
            fprintf(stderr, "[go] community %d dropped genes: ", cid);
            for (size_t i = 0; i < unmapped.n; i++)
                fprintf(stderr, "%s%s", i ? ", " : "", unmapped.items[i]);
            fprintf(stderr, "\n");
        }

        if (ensg_list.n == 0) {
            fprintf(stderr,
                "[go] community %d skipped: no ENSG to submit (every gene unmapped)\n", cid);
            n_failed++;

            for (size_t i = 0; i < n_genes; i++) free(genes[i]);
            free(genes);
            strvec_free(&ensg_list);
            strvec_free(&unmapped);
            continue;
        }

        /* ---- addList ---- */

        Buf inner;
        buf_init(&inner);

        /* Comma-join the ENSG ids */
        buf_puts(&inner, "<args0>");
        for (size_t i = 0; i < ensg_list.n; i++) {
            if (i) buf_puts(&inner, ",");
            buf_puts(&inner, ensg_list.items[i]);
        }
        buf_puts(&inner, "</args0><args1>");
        xml_escape_append(&inner, gene_id_type);
        buf_puts(&inner, "</args1><args2>");

        char list_name[64];
        snprintf(list_name, sizeof(list_name), "community_%d", cid);
        buf_puts(&inner, list_name);
        buf_puts(&inner, "</args2><args3>0</args3>");

        char *resp = david_call(&dc, "addList", inner.data, timeout, verbose);
        buf_free(&inner);

        if (!resp) {
            fprintf(stderr, "[go] community %d: DAVID addList failed\n", cid);
            n_failed++;
            goto next_community;
        }

        {
            char *val = NULL;
            int ok = xml_find_text(resp, "return", &val);
            double mapped = (ok && val) ? atof(val) : 0.0;
            free(val);
            free(resp);

            if (mapped <= 0.0) {
                fprintf(stderr,
                    "[go] community %d skipped: addList returned 0 (DAVID recognised no ENSG)\n", cid);
                n_failed++;
                goto next_community;
            }
        }

        /* ---- setCategories ---- */

        buf_init(&inner);
        buf_puts(&inner, "<args0>");
        xml_escape_append(&inner, categories);
        buf_puts(&inner, "</args0>");

        resp = david_call(&dc, "setCategories", inner.data, timeout, verbose);
        buf_free(&inner);
        free(resp);   /* this operation's return value is not used */

        /* ---- getChartReport ---- */

        buf_init(&inner);
        {
            char num[64];
            snprintf(num, sizeof(num), "%.17g", pval_threshold);
            buf_puts(&inner, "<args0>");
            buf_puts(&inner, num);
            buf_puts(&inner, "</args0><args1>");
            snprintf(num, sizeof(num), "%d", min_gene_count);
            buf_puts(&inner, num);
            buf_puts(&inner, "</args1>");
        }

        resp = david_call(&dc, "getChartReport", inner.data, timeout, verbose);
        buf_free(&inner);

        if (!resp) {
            fprintf(stderr, "[go] community %d: DAVID getChartReport failed\n", cid);
            n_failed++;
            goto next_community;
        }

        /* ---- Parse records ---- */

        StrVec records;
        strvec_init(&records);
        extract_records(resp, &records);
        free(resp);

        /* ---- Write CSV ---- */

        char csv_path[8192];
        snprintf(csv_path, sizeof(csv_path), "%s/community_%d_go.csv", go_dir, cid);

        /* Leave 8 extra bytes for the ".tmp" suffix to avoid snprintf truncation warnings */
        char tmp_path[8192 + 8];
        FILE *out = open_atomic(csv_path, tmp_path, sizeof(tmp_path));
        if (!out) {
            fprintf(stderr, "ERROR: cannot write %s\n", csv_path);
            n_failed++;
            strvec_free(&records);
            goto next_community;
        }

        /* Header */
        for (int c = 0; c < N_CHART_FIELDS; c++) {
            if (c) fputc(',', out);
            fputs(CHART_FIELDS[c], out);
        }
        fputs(",neg_log10_benjamini\n", out);

        /* Data rows */
        int n_written = 0;

        for (size_t r = 0; r < records.n; r++) {
            char *vals[N_CHART_FIELDS];
            int have_any = 0;

            for (int c = 0; c < N_CHART_FIELDS; c++) {
                char *v = NULL;
                if (xml_find_text(records.items[r], CHART_FIELDS[c], &v)) {
                    vals[c] = v;
                    have_any = 1;
                } else {
                    vals[c] = xstrdup("");
                }
            }

            if (!have_any) {
                for (int c = 0; c < N_CHART_FIELDS; c++) free(vals[c]);
                continue;
            }

            /* benjamini is used to compute neg_log10_benjamini */
            double benj = NAN;
            if (vals[11][0]) {
                char *end = NULL;
                double v = strtod(vals[11], &end);
                if (end != vals[11]) benj = v;
            }

            double neg_log = NAN;
            if (!isnan(benj)) {
                double clipped = benj < 1e-300 ? 1e-300 : benj;
                neg_log = -log10(clipped);
            }

            for (int c = 0; c < N_CHART_FIELDS; c++) {
                if (c) fputc(',', out);
                csv_field(out, vals[c]);
            }

            fputc(',', out);
            if (isnan(neg_log)) fputs("", out);
            else fprintf(out, "%.17g", neg_log);
            fputc('\n', out);

            n_written++;

            for (int c = 0; c < N_CHART_FIELDS; c++) free(vals[c]);
        }

        fclose(out);
        commit_atomic(csv_path, tmp_path);

        fprintf(stderr, "[go] community %d: GO result written to %s (%d rows)\n",
                cid, csv_path, n_written);

        if (n_written == 0) {
            fprintf(stderr, "[go] community %d: DAVID returned no term.\n", cid);
        }

        n_ok++;

        strvec_free(&records);

next_community:
        for (size_t i = 0; i < n_genes; i++) free(genes[i]);
        free(genes);
        strvec_free(&ensg_list);
        strvec_free(&unmapped);
    }

    fprintf(stderr,
        "[go] GO enrichment done: %d communities succeeded, %d failed; results in %s\n",
        n_ok, n_failed, go_dir);

    /* ---- Cleanup ---- */

    david_client_free(&dc);
    free(chosen);
    commlist_free(&all);
    s2s_free(&symbol_to_ensg);

    return n_failed == 0 ? 0 : 1;
}
