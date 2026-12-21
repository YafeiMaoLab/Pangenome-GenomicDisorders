
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
#include <time.h>
#include <stdarg.h>
#include <errno.h>
#include <unistd.h>
#include <sys/stat.h>
#include <limits.h>

#define MAX_RUNS 4096
#define RADIX 65536
#define PATH_BUF 8192

typedef struct {
    uint64_t node;
    uint32_t region;
    uint32_t pad;
} Record;

typedef struct {
    char *name;
    char *sample;
    int sample_id;
} Region;

typedef struct {
    Record rec;
    int file_id;
} HeapItem;

static Region *regions = NULL;
static int nregions = 0;
static int region_cap = 0;
static int nsamples = 0;
static int words = 0;
static uint64_t *adj = NULL;
static uint64_t *all_mask = NULL;
static uint64_t *sample_masks = NULL;
static int *sample_stamp = NULL;
static int *members = NULL;
static int *touched = NULL;
static int ntouched = 0;
static int nmembers = 0;
static int stamp = 0;
static HeapItem *heap = NULL;
static int heap_size = 0;
static FILE **run_files = NULL;
static char **run_paths = NULL;
static int nruns = 0;
static char workdir[PATH_BUF];
static double begin_time;

double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec / 1e9;
}

void logmsg(const char *fmt, ...) {
    time_t t = time(NULL);
    struct tm tm;
    localtime_r(&t, &tm);
    fprintf(stderr, "[%04d-%02d-%02d %02d:%02d:%02d] ", tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec);
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, "\n");
    fflush(stderr);
}

void die(const char *message) {
    logmsg("ERROR: %s", message);
    exit(EXIT_FAILURE);
}

void *xmalloc(size_t size) {
    void *p = malloc(size ? size : 1);
    if (!p) die("Memory allocation failed");
    return p;
}

void *xcalloc(size_t n, size_t size) {
    void *p = calloc(n ? n : 1, size ? size : 1);
    if (!p) die("Memory allocation failed");
    return p;
}

char *xstrdup(const char *s) {
    char *p = strdup(s);
    if (!p) die("String allocation failed");
    return p;
}

void add_region(const char *name) {
    for (int i = 0; i < nregions; i++) {
        if (strcmp(regions[i].name, name) == 0) return;
    }
    const char *a = strchr(name, '@');
    if (!a) return;
    const char *b = strchr(a + 1, '@');
    if (!b || b == a + 1) return;
    if (nregions == region_cap) {
        region_cap = region_cap ? region_cap * 2 : 4096;
        regions = realloc(regions, (size_t)region_cap * sizeof(Region));
        if (!regions) die("Region allocation failed");
    }
    size_t len = (size_t)(b - name);
    char *sample = xmalloc(len + 1);
    memcpy(sample, name, len);
    sample[len] = '\0';
    sample[a - name] = '_';
    int sid = -1;
    for (int i = 0; i < nregions; i++) {
        if (strcmp(regions[i].sample, sample) == 0) {
            sid = regions[i].sample_id;
            break;
        }
    }
    if (sid < 0) sid = nsamples++;
    regions[nregions].name = xstrdup(name);
    regions[nregions].sample = sample;
    regions[nregions].sample_id = sid;
    nregions++;
}

void load_regions(const char *path, const char *chrom) {
    FILE *fp = fopen(path, "r");
    if (!fp) die("Cannot open al.can.pos.new");
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, fp) != -1) {
        char *save = NULL;
        char *chr = strtok_r(line, " \t\r\n", &save);
        if (!chr) continue;
        if (strcmp(chrom, "all") != 0 && strcmp(chr, chrom) != 0) continue;
        if (!strtok_r(NULL, " \t\r\n", &save)) continue;
        if (!strtok_r(NULL, " \t\r\n", &save)) continue;
        char *region = strtok_r(NULL, " \t\r\n", &save);
        if (region) add_region(region);
    }
    free(line);
    fclose(fp);
    words = (nregions + 63) / 64;
    logmsg("[1/4] Regions=%d, samples=%d, chromosome=%s", nregions, nsamples, chrom);
    if (!nregions) die("No regions found");
}

void radix_sort(Record *data, Record *tmp, size_t n) {
    size_t *count = xmalloc(RADIX * sizeof(size_t));
    Record *src = data;
    Record *dst = tmp;
    for (int pass = 0; pass < 6; pass++) {
        memset(count, 0, RADIX * sizeof(size_t));
        int shift = pass < 2 ? pass * 16 : (pass - 2) * 16;
        for (size_t i = 0; i < n; i++) {
            uint64_t key = pass < 2 ? src[i].region : src[i].node;
            count[(key >> shift) & 65535]++;
        }
        size_t sum = 0;
        for (size_t i = 0; i < RADIX; i++) {
            size_t v = count[i];
            count[i] = sum;
            sum += v;
        }
        for (size_t i = 0; i < n; i++) {
            uint64_t key = pass < 2 ? src[i].region : src[i].node;
            dst[count[(key >> shift) & 65535]++] = src[i];
        }
        Record *swap = src;
        src = dst;
        dst = swap;
    }
    if (src != data) memcpy(data, src, n * sizeof(Record));
    free(count);
}

void write_run(Record *data, Record *tmp, size_t n) {
    if (!n) return;
    if (nruns >= MAX_RUNS) die("Too many sorted runs; increase chunk size");
    radix_sort(data, tmp, n);
    char path[PATH_BUF];
    int ret = snprintf(path, sizeof(path), "%s/run_%05d.bin", workdir, nruns);
    if (ret < 0 || (size_t)ret >= sizeof(path)) die("Temporary path too long");
    FILE *fp = fopen(path, "wb");
    if (!fp) die("Cannot create temporary run");
    Record previous = {0};
    int has_previous = 0;
    size_t written = 0;
    for (size_t i = 0; i < n; i++) {
        if (has_previous && previous.node == data[i].node && previous.region == data[i].region) continue;
        if (fwrite(&data[i], sizeof(Record), 1, fp) != 1) die("Cannot write temporary run");
        previous = data[i];
        has_previous = 1;
        written++;
    }
    if (fclose(fp) != 0) die("Failed to close temporary run");
    run_paths[nruns] = xstrdup(path);
    nruns++;
    logmsg("[2/4] Sorted chunk %d: input=%zu, unique=%zu, elapsed=%.1fs", nruns, n, written, now_sec() - begin_time);
}

int parse_node(char *line, uint64_t *node) {
    char *p = line;
    for (int k = 0; k < 7; k++) {
        char *tab = strchr(p, '\t');
        if (!tab) return 0;
        p = tab + 1;
    }
    char *end = strchr(p, '\t');
    if (end) *end = '\0';
    p[strcspn(p, "\r\n")] = '\0';
    if (!*p || *p == '-') return 0;
    errno = 0;
    char *tail = NULL;
    unsigned long long value = strtoull(p, &tail, 10);
    if (errno || tail == p || *tail) return 0;
    *node = (uint64_t)value;
    return 1;
}

void extract_and_sort(const char *anchor_dir, size_t chunk_size, int progress) {
    Record *buffer = xmalloc(chunk_size * sizeof(Record));
    Record *tmp = xmalloc(chunk_size * sizeof(Record));
    size_t used = 0;
    uint64_t total = 0;
    uint64_t invalid = 0;
    int found = 0;
    int missing = 0;
    char path[PATH_BUF];
    for (int i = 0; i < nregions; i++) {
        int ret = snprintf(path, sizeof(path), "%s/%s_%s.bed", anchor_dir, regions[i].sample, regions[i].name);
        if (ret < 0 || (size_t)ret >= sizeof(path)) die("Anchor filename too long");
        FILE *fp = fopen(path, "r");
        if (!fp) {
            missing++;
            if (missing <= 10) logmsg("WARNING: missing %s", path);
            continue;
        }
        found++;
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, fp) != -1) {
            uint64_t node;
            if (!parse_node(line, &node)) {
                invalid++;
                continue;
            }
            buffer[used].node = node;
            buffer[used].region = (uint32_t)i;
            buffer[used].pad = 0;
            used++;
            total++;
            if (used == chunk_size) {
                write_run(buffer, tmp, used);
                used = 0;
            }
        }
        free(line);
        fclose(fp);
        if ((i + 1) % progress == 0 || i + 1 == nregions) {
            logmsg("[2/4] Regions=%d/%d, found=%d, missing=%d, records=%" PRIu64 ", invalid=%" PRIu64 ", elapsed=%.1fs", i + 1, nregions, found, missing, total, invalid, now_sec() - begin_time);
        }
    }
    if (used) write_run(buffer, tmp, used);
    free(buffer);
    free(tmp);
    logmsg("[2/4] Extraction finished: records=%" PRIu64 ", runs=%d, missing=%d", total, nruns, missing);
    if (!nruns) die("No valid graph nodes found");
}

int heap_less(HeapItem a, HeapItem b) {
    if (a.rec.node != b.rec.node) return a.rec.node < b.rec.node;
    if (a.rec.region != b.rec.region) return a.rec.region < b.rec.region;
    return a.file_id < b.file_id;
}

void heap_push(HeapItem item) {
    int i = ++heap_size;
    while (i > 1 && heap_less(item, heap[i / 2])) {
        heap[i] = heap[i / 2];
        i /= 2;
    }
    heap[i] = item;
}

HeapItem heap_pop(void) {
    HeapItem top = heap[1];
    HeapItem last = heap[heap_size--];
    if (heap_size) {
        int i = 1;
        while (i * 2 <= heap_size) {
            int child = i * 2;
            if (child + 1 <= heap_size && heap_less(heap[child + 1], heap[child])) child++;
            if (!heap_less(heap[child], last)) break;
            heap[i] = heap[child];
            i = child;
        }
        heap[i] = last;
    }
    return top;
}

void process_node(void) {
    if (nmembers < 2) return;
    stamp++;
    ntouched = 0;
    memset(all_mask, 0, (size_t)words * sizeof(uint64_t));
    for (int k = 0; k < nmembers; k++) {
        int id = members[k];
        int sid = regions[id].sample_id;
        if (sample_stamp[sid] != stamp) {
            sample_stamp[sid] = stamp;
            touched[ntouched++] = sid;
            memset(sample_masks + (size_t)sid * words, 0, (size_t)words * sizeof(uint64_t));
        }
        uint64_t bit = 1ULL << (id % 64);
        all_mask[id / 64] |= bit;
        sample_masks[(size_t)sid * words + id / 64] |= bit;
    }
    if (ntouched < 2) return;
    for (int k = 0; k < nmembers; k++) {
        int id = members[k];
        int sid = regions[id].sample_id;
        uint64_t *dest = adj + (size_t)id * words;
        uint64_t *same = sample_masks + (size_t)sid * words;
        for (int w = 0; w < words; w++) {
            dest[w] |= all_mask[w] & ~same[w];
        }
    }
}

void merge_and_build(uint64_t node_progress) {
    adj = xcalloc((size_t)nregions * words, sizeof(uint64_t));
    all_mask = xcalloc(words, sizeof(uint64_t));
    sample_masks = xcalloc((size_t)nsamples * words, sizeof(uint64_t));
    sample_stamp = xcalloc(nsamples, sizeof(int));
    members = xmalloc((size_t)nregions * sizeof(int));
    touched = xmalloc((size_t)nsamples * sizeof(int));
    run_files = xcalloc(nruns, sizeof(FILE *));
    heap = xmalloc((size_t)(nruns + 1) * sizeof(HeapItem));
    for (int i = 0; i < nruns; i++) {
        run_files[i] = fopen(run_paths[i], "rb");
        if (!run_files[i]) die("Cannot read temporary run");
        setvbuf(run_files[i], NULL, _IOFBF, 1024 * 1024);
        Record rec;
        if (fread(&rec, sizeof(Record), 1, run_files[i]) == 1) {
            HeapItem item = {rec, i};
            heap_push(item);
        }
    }
    uint64_t current_node = 0;
    uint64_t previous_node = 0;
    uint32_t previous_region = 0;
    uint64_t unique_nodes = 0;
    uint64_t merged_records = 0;
    int has_current = 0;
    int has_previous = 0;
    logmsg("[3/4] Merging %d sorted runs and building region pairs", nruns);
    while (heap_size) {
        HeapItem item = heap_pop();
        Record rec = item.rec;
        Record next;
        if (fread(&next, sizeof(Record), 1, run_files[item.file_id]) == 1) {
            HeapItem new_item = {next, item.file_id};
            heap_push(new_item);
        }
        merged_records++;
        if (!has_current || rec.node != current_node) {
            if (has_current) {
                process_node();
                unique_nodes++;
                if (node_progress && unique_nodes % node_progress == 0) {
                    logmsg("[3/4] Unique nodes=%" PRIu64 ", merged records=%" PRIu64 ", elapsed=%.1fs", unique_nodes, merged_records, now_sec() - begin_time);
                }
            }
            current_node = rec.node;
            nmembers = 0;
            has_current = 1;
        }
        if (has_previous && rec.node == previous_node && rec.region == previous_region) continue;
        if (nmembers >= nregions) die("Too many region members for one node");
        members[nmembers++] = (int)rec.region;
        previous_node = rec.node;
        previous_region = rec.region;
        has_previous = 1;
    }
    if (has_current) {
        process_node();
        unique_nodes++;
    }
    for (int i = 0; i < nruns; i++) fclose(run_files[i]);
    logmsg("[3/4] Finished: nodes=%" PRIu64 ", merged records=%" PRIu64 ", elapsed=%.1fs", unique_nodes, merged_records, now_sec() - begin_time);
}

void write_pairs(const char *output, int progress) {
    FILE *out = fopen(output, "w");
    if (!out) die("Cannot create output file");
    setvbuf(out, NULL, _IOFBF, 1024 * 1024);
    fprintf(out, "sample_A\tregion_A\tsample_B\tregion_B\n");
    uint64_t count = 0;
    logmsg("[4/4] Writing unique cross-sample region pairs");
    for (int i = 0; i < nregions; i++) {
        uint64_t *row = adj + (size_t)i * words;
        for (int w = i / 64; w < words; w++) {
            uint64_t mask = row[w];
            if (w == i / 64) {
                int shift = i % 64;
                mask &= shift == 63 ? 0ULL : (~0ULL << (shift + 1));
            }
            while (mask) {
                int bit = __builtin_ctzll(mask);
                int j = w * 64 + bit;
                if (j < nregions) {
                    fprintf(out, "%s\t%s\t%s\t%s\n", regions[i].sample, regions[i].name, regions[j].sample, regions[j].name);
                    count++;
                }
                mask &= mask - 1;
            }
        }
        if ((i + 1) % progress == 0 || i + 1 == nregions) {
            logmsg("[4/4] Regions=%d/%d, pairs=%" PRIu64, i + 1, nregions, count);
        }
    }
    if (fclose(out) != 0) die("Failed writing pair output");
    logmsg("DONE: pairs=%" PRIu64 ", elapsed=%.1fs, output=%s", count, now_sec() - begin_time, output);
}

void cleanup(void) {
    for (int i = 0; i < nruns; i++) {
        unlink(run_paths[i]);
        free(run_paths[i]);
    }
    rmdir(workdir);
}

int main(int argc, char **argv) {
    if (argc < 5 || argc > 8) {
        fprintf(stderr, "Usage: %s al.can.pos.new anchor_dir chromosome output.tsv [tmp_parent] [chunk_records] [progress]\n", argv[0]);
        return 1;
    }
    const char *input = argv[1];
    const char *anchor_dir = argv[2];
    const char *chrom = argv[3];
    const char *output = argv[4];
    const char *tmp_parent = argc >= 6 ? argv[5] : "/tmp";
    size_t chunk_size = argc >= 7 ? strtoull(argv[6], NULL, 10) : 5000000;
    int progress = argc >= 8 ? atoi(argv[7]) : 100;
    if (!chunk_size || !progress) die("Invalid chunk size or progress interval");
    begin_time = now_sec();
    logmsg("[1/4] Loading regions");
    load_regions(input, chrom);
    run_paths = xcalloc(MAX_RUNS, sizeof(char *));
    int ret = snprintf(workdir, sizeof(workdir), "%s/nodepair_XXXXXX", tmp_parent);
    if (ret < 0 || (size_t)ret >= sizeof(workdir)) die("Temporary directory path too long");
    if (!mkdtemp(workdir)) die("Cannot create temporary directory");
    logmsg("[2/4] Extracting nodes and sorting in C, chunk=%zu, tmp=%s", chunk_size, workdir);
    extract_and_sort(anchor_dir, chunk_size, progress);
    merge_and_build(1000000);
    write_pairs(output, progress);
    cleanup();
    return 0;
}

