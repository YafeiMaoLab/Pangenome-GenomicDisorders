
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <inttypes.h>
#include <limits.h>
#include <unistd.h>
#include <sys/stat.h>

#define MAX_PATH_LEN 8192

typedef struct {
    uint64_t node;
    uint32_t region;
    uint32_t start;
    uint32_t end;
    uint32_t pad;
} Record;

typedef struct {
    char *name;
    char *sample;
    char *chr;
} Region;

typedef struct {
    uint32_t a, b;
    uint32_t as, ae, bs, be;
    int found;
} Pair;

typedef struct {
    uint32_t id, start, end;
} Member;

typedef struct {
    Record rec;
    int source;
} HeapItem;

static Region *regions;
static Pair *pairs;
static int nr = 0, np = 0, rc = 0, pc = 0;
static int *pair_index;
static FILE **run_files;
static char **run_names;
static int nrun = 0, run_cap = 0;
static HeapItem *heap;
static int heap_n = 0;
static Member *members;
static int member_n = 0;
static char tmpdir[MAX_PATH_LEN];
static double t0;

static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec / 1e9;
}

static void progress(const char *msg, uint64_t count) {
    fprintf(stderr, "[%.1fs] %s: %" PRIu64 "\n", seconds() - t0, msg, count);
    fflush(stderr);
}

static void fatal(const char *msg) {
    fprintf(stderr, "ERROR: %s\n", msg);
    exit(1);
}

static void *alloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) fatal("Out of memory");
    return p;
}

static void *grow(void *p, size_t n) {
    void *q = realloc(p, n);
    if (!q) fatal("Out of memory");
    return q;
}

static int region_id(const char *name, const char *sample) {
    for (int i = 0; i < nr; i++) {
        if (!strcmp(regions[i].name, name)) {
            if (strcmp(regions[i].sample, sample)) fatal("Region sample mismatch");
            return i;
        }
    }
    if (nr == rc) {
        rc = rc ? rc * 2 : 4096;
        regions = grow(regions, (size_t)rc * sizeof(Region));
    }
    char *copy = strdup(name);
    if (!copy) fatal("Out of memory");
    char *last = strrchr(copy, '@');
    if (!last) fatal("Invalid region ID");
    *last = 0;
    last = strrchr(copy, '@');
    if (!last) fatal("Invalid region ID");
    *last = 0;
    last = strrchr(copy, '@');
    if (!last) fatal("Invalid region ID");
    regions[nr].chr = strdup(last + 1);
    regions[nr].name = strdup(name);
    regions[nr].sample = strdup(sample);
    free(copy);
    if (!regions[nr].chr || !regions[nr].name || !regions[nr].sample) fatal("Out of memory");
    return nr++;
}

static void load_pairs(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) fatal("Cannot open pair file");
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, fp) != -1) {
        char *save = NULL;
        char *sa = strtok_r(line, "\t\r\n", &save);
        char *ra = strtok_r(NULL, "\t\r\n", &save);
        char *sb = strtok_r(NULL, "\t\r\n", &save);
        char *rb = strtok_r(NULL, "\t\r\n", &save);
        if (!sa || !ra || !sb || !rb) continue;
        if (!strcmp(sa, "sample_A") && !strcmp(ra, "region_A")) continue;
        int a = region_id(ra, sa);
        int b = region_id(rb, sb);
        if (a == b || !strcmp(sa, sb)) continue;
        if (np == pc) {
            pc = pc ? pc * 2 : 1048576;
            pairs = grow(pairs, (size_t)pc * sizeof(Pair));
        }
        pairs[np++] = (Pair){(uint32_t)a, (uint32_t)b, UINT32_MAX, 0, UINT32_MAX, 0, 0};
    }
    free(line);
    fclose(fp);
    if (!nr || !np) fatal("No valid region pairs");
    pair_index = alloc((size_t)nr * nr * sizeof(int));
    for (size_t i = 0; i < (size_t)nr * nr; i++) pair_index[i] = -1;
    for (int i = 0; i < np; i++) {
        int a = pairs[i].a, b = pairs[i].b;
        if (pair_index[(size_t)a * nr + b] >= 0) fatal("Duplicate region pair");
        pair_index[(size_t)a * nr + b] = i;
        pair_index[(size_t)b * nr + a] = i;
    }
    fprintf(stderr, "[1/4] Regions=%d, pairs=%d, elapsed=%.1fs\n", nr, np, seconds() - t0);
}

static int cmp_record(const void *aa, const void *bb) {
    const Record *a = aa, *b = bb;
    if (a->node != b->node) return a->node < b->node ? -1 : 1;
    if (a->region != b->region) return a->region < b->region ? -1 : 1;
    return 0;
}

static void write_run(Record *buffer, size_t n) {
    if (!n) return;
    qsort(buffer, n, sizeof(Record), cmp_record);
    if (nrun == run_cap) {
        run_cap = run_cap ? run_cap * 2 : 256;
        run_names = grow(run_names, (size_t)run_cap * sizeof(char *));
    }
    char path[MAX_PATH_LEN];
    if (snprintf(path, sizeof(path), "%s/run_%05d.bin", tmpdir, nrun) >= (int)sizeof(path)) fatal("Run path too long");
    FILE *fp = fopen(path, "wb");
    if (!fp) fatal("Cannot write temporary run");
    if (fwrite(buffer, sizeof(Record), n, fp) != n) fatal("Failed writing run");
    if (fclose(fp)) fatal("Failed closing run");
    run_names[nrun++] = strdup(path);
    fprintf(stderr, "[2/4] Sorted chunk=%d, records=%zu, elapsed=%.1fs\n", nrun, n, seconds() - t0);
}

static int parse_bed(char *line, uint64_t *node, uint32_t *start, uint32_t *end, const char *expected_chr) {
    char *fields[9];
    char *p = line;
    for (int i = 0; i < 9; i++) {
        fields[i] = p;
        char *tab = strchr(p, '\t');
        if (tab) {
            *tab = 0;
            p = tab + 1;
        } else if (i < 8) {
            return 0;
        }
    }
    fields[8][strcspn(fields[8], "\r\n")] = 0;
    if (strcmp(fields[3], expected_chr)) return 0;
    if (!*fields[4] || !*fields[5] || !*fields[7]) return 0;
    char *tail;
    unsigned long long v = strtoull(fields[7], &tail, 10);
    if (*tail || tail == fields[7]) return 0;
    unsigned long s = strtoul(fields[4], &tail, 10);
    if (*tail || tail == fields[4] || s > UINT32_MAX) return 0;
    unsigned long e = strtoul(fields[5], &tail, 10);
    if (*tail || tail == fields[5] || e > UINT32_MAX) return 0;
    *node = v;
    *start = s < e ? s : e;
    *end = s > e ? s : e;
    return 1;
}

static void extract_nodes(const char *anchor_dir, size_t chunk) {
    Record *buffer = alloc(chunk * sizeof(Record));
    size_t used = 0;
    uint64_t total = 0, skipped = 0;
    int missing = 0;
    char path[MAX_PATH_LEN];
    for (int i = 0; i < nr; i++) {
        if (snprintf(path, sizeof(path), "%s/%s_%s.bed", anchor_dir, regions[i].sample, regions[i].name) >= (int)sizeof(path)) fatal("BED path too long");
        FILE *fp = fopen(path, "r");
        if (!fp) {
            if (++missing <= 10) fprintf(stderr, "WARNING: Missing %s\n", path);
            continue;
        }
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, fp) != -1) {
            uint64_t node;
            uint32_t s, e;
            if (!parse_bed(line, &node, &s, &e, regions[i].chr)) {
                skipped++;
                continue;
            }
            buffer[used++] = (Record){node, (uint32_t)i, s, e, 0};
            total++;
            if (used == chunk) {
                write_run(buffer, used);
                used = 0;
            }
        }
        free(line);
        fclose(fp);
        if ((i + 1) % 100 == 0 || i + 1 == nr) {
            fprintf(stderr, "[2/4] BED=%d/%d, records=%" PRIu64 ", skipped=%" PRIu64 ", missing=%d, elapsed=%.1fs\n", i + 1, nr, total, skipped, missing, seconds() - t0);
        }
    }
    if (used) write_run(buffer, used);
    free(buffer);
    if (!nrun) fatal("No node records extracted");
    fprintf(stderr, "[2/4] Extraction finished, runs=%d, records=%" PRIu64 "\n", nrun, total);
}

static int less(HeapItem a, HeapItem b) {
    if (a.rec.node != b.rec.node) return a.rec.node < b.rec.node;
    return a.rec.region < b.rec.region;
}

static void push(HeapItem x) {
    int i = ++heap_n;
    while (i > 1 && less(x, heap[i / 2])) {
        heap[i] = heap[i / 2];
        i /= 2;
    }
    heap[i] = x;
}

static HeapItem pop(void) {
    HeapItem top = heap[1];
    HeapItem last = heap[heap_n--];
    if (!heap_n) return top;
    int i = 1;
    while (i * 2 <= heap_n) {
        int c = i * 2;
        if (c < heap_n && less(heap[c + 1], heap[c])) c++;
        if (!less(heap[c], last)) break;
        heap[i] = heap[c];
        i = c;
    }
    heap[i] = last;
    return top;
}

static void process_node(void) {
    for (int i = 0; i < member_n; i++) {
        for (int j = i + 1; j < member_n; j++) {
            int a = members[i].id;
            int b = members[j].id;
            int k = pair_index[(size_t)a * nr + b];
            if (k < 0) continue;
            Pair *p = &pairs[k];
            Member *ma = p->a == (uint32_t)a ? &members[i] : &members[j];
            Member *mb = p->b == (uint32_t)b ? &members[j] : &members[i];
            if (ma->start < p->as) p->as = ma->start;
            if (ma->end > p->ae) p->ae = ma->end;
            if (mb->start < p->bs) p->bs = mb->start;
            if (mb->end > p->be) p->be = mb->end;
            p->found = 1;
        }
    }
}

static void merge_nodes(void) {
    heap = alloc((size_t)(nrun + 1) * sizeof(HeapItem));
    run_files = alloc((size_t)nrun * sizeof(FILE *));
    members = alloc((size_t)nr * sizeof(Member));
    for (int i = 0; i < nrun; i++) {
        run_files[i] = fopen(run_names[i], "rb");
        if (!run_files[i]) fatal("Cannot open run");
        setvbuf(run_files[i], NULL, _IOFBF, 1048576);
        Record rec;
        if (fread(&rec, sizeof(Record), 1, run_files[i]) == 1) push((HeapItem){rec, i});
    }
    uint64_t current = 0, count = 0, rows = 0;
    int active = 0;
    fprintf(stderr, "[3/4] Merging %d sorted runs\n", nrun);
    while (heap_n) {
        HeapItem x = pop();
        Record r = x.rec, next;
        if (fread(&next, sizeof(Record), 1, run_files[x.source]) == 1) push((HeapItem){next, x.source});
        rows++;
        if (!active || r.node != current) {
            if (active) {
                process_node();
                count++;
                if (count % 100000 == 0) {
                    fprintf(stderr, "[3/4] Nodes=%" PRIu64 ", records=%" PRIu64 ", elapsed=%.1fs\n", count, rows, seconds() - t0);
                }
            }
            current = r.node;
            member_n = 0;
            active = 1;
        }
        if (member_n && members[member_n - 1].id == r.region) {
            Member *m = &members[member_n - 1];
            if (r.start < m->start) m->start = r.start;
            if (r.end > m->end) m->end = r.end;
        } else {
            if (member_n >= nr) fatal("Member limit exceeded");
            members[member_n++] = (Member){r.region, r.start, r.end};
        }
    }
    if (active) {
        process_node();
        count++;
    }
    for (int i = 0; i < nrun; i++) fclose(run_files[i]);
    fprintf(stderr, "[3/4] Finished, nodes=%" PRIu64 ", records=%" PRIu64 ", elapsed=%.1fs\n", count, rows, seconds() - t0);
}

static void write_output(const char *path) {
    FILE *out = fopen(path, "w");
    if (!out) fatal("Cannot create output");
    setvbuf(out, NULL, _IOFBF, 1048576);
    fprintf(out, "sample_A\tregion_A\tsample_B\tregion_B\tA_chr\tA_start\tA_end\tB_chr\tB_start\tB_end\n");
    uint64_t written = 0, absent = 0;
    for (int i = 0; i < np; i++) {
        Pair *p = &pairs[i];
        Region *a = &regions[p->a], *b = &regions[p->b];
        if (!p->found) {
            fprintf(out, "%s\t%s\t%s\t%s\t.\t.\t.\t.\t.\t.\n", a->sample, a->name, b->sample, b->name);
            absent++;
        } else {
            fprintf(out, "%s\t%s\t%s\t%s\t%s\t%u\t%u\t%s\t%u\t%u\n", a->sample, a->name, b->sample, b->name, a->chr, p->as, p->ae, b->chr, p->bs, p->be);
        }
        written++;
        if ((i + 1) % 100000 == 0) progress("[4/4] Written pairs", written);
    }
    if (fclose(out)) fatal("Failed closing output");
    fprintf(stderr, "DONE: pairs=%" PRIu64 ", without_common_node=%" PRIu64 ", elapsed=%.1fs\n", written, absent, seconds() - t0);
}

int main(int argc, char **argv) {
    if (argc < 4 || argc > 6) {
        fprintf(stderr, "Usage: %s region_pairs.tsv graph_anchor_dir output.tsv [tmp_parent] [chunk_records]\n", argv[0]);
        return 1;
    }
    t0 = seconds();
    const char *parent = argc >= 5 ? argv[4] : "/tmp";
    size_t chunk = argc >= 6 ? strtoull(argv[5], NULL, 10) : 5000000;
    if (!chunk) fatal("Invalid chunk size");
    fprintf(stderr, "[1/4] Loading region pairs\n");
    load_pairs(argv[1]);
    if (snprintf(tmpdir, sizeof(tmpdir), "%s/coordmerge_XXXXXX", parent) >= (int)sizeof(tmpdir)) fatal("Temporary path too long");
    if (!mkdtemp(tmpdir)) fatal("Cannot create temporary directory");
    fprintf(stderr, "[2/4] Extracting node coordinates, temporary directory=%s\n", tmpdir);
    extract_nodes(argv[2], chunk);
    merge_nodes();
    fprintf(stderr, "[4/4] Writing coordinates\n");
    write_output(argv[3]);
    for (int i = 0; i < nrun; i++) {
        unlink(run_names[i]);
        free(run_names[i]);
    }
    rmdir(tmpdir);
    return 0;
}

