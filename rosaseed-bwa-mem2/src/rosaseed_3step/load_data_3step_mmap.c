/*************************************************************************************
                           The MIT License

   RosaSeed (RosaSeed: Fast and Accurate Short Read Alignment Using a Configurable Seeding Strategy),
   Copyright (C) 2026  University of Alberta, Gandhi Shyama.
   Authors: Shyama Gandhi, Bruce F. Cockburn

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Contacts: Shyama Gandhi <smgandhi@ualberta.ca>

*****************************************************************************************/
#include <errno.h>
#include "load_data.h"
#include "file_dec.h"
#include "helper_functions.h"
#include "read_init.h"

#ifndef _GNU_SOURCE
#  define _GNU_SOURCE
#endif
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <pthread.h>
#include <time.h>

uint32_t no_of_jumps, _jtable_string_length;

uint64_t BWT_SIZE_REFERENCE_SIZE = 0;
uint64_t rosaseed_L              = 0;

void rosaseed_3step_read_index_metadata(void)
{
    FILE *f = fopen(OCC_BIN_FILE, "rb");
    if (!f) {
        fprintf(stderr, "[FATAL] cannot open %s to read the index header: %s\n",
                OCC_BIN_FILE, strerror(errno));
        exit(EXIT_FAILURE);
    }
    rs3_occ_full_header_t hdr;
    if (fread(&hdr, sizeof hdr, 1, f) != 1) {
        fprintf(stderr, "[FATAL] %s: short read on the index header\n", OCC_BIN_FILE);
        exit(EXIT_FAILURE);
    }
    fclose(f);

    if (hdr.magic != RS3_OCC_MAGIC) {
        fprintf(stderr,
            "[FATAL] %s: magic 0x%016llX, expected 0x%016llX. This is not a 3-step\n"
            "        index; a 1-step or 2-step index cannot be used here.\n",
            OCC_BIN_FILE,
            (unsigned long long)hdr.magic, (unsigned long long)RS3_OCC_MAGIC);
        exit(EXIT_FAILURE);
    }
    if (hdr.alphabet_size != ALPHABET_SIZE || hdr.occ_interval != OCC_INTERVAL) {
        fprintf(stderr, "[FATAL] %s: alphabet %u / interval %u, expected %d / %d\n",
                OCC_BIN_FILE, hdr.alphabet_size, hdr.occ_interval,
                ALPHABET_SIZE, OCC_INTERVAL);
        exit(EXIT_FAILURE);
    }

    BWT_SIZE_REFERENCE_SIZE = hdr.bwt_len_total_with_dollar;

    uint64_t derived = BWT_SIZE_REFERENCE_SIZE - 1ULL;
    if (derived % 2ULL != 0ULL) {
        fprintf(stderr,
            "[FATAL] %s: derived text length %llu is odd. It must be 2*(L-2) for a\n"
            "        3-step index, so this header is inconsistent.\n",
            OCC_BIN_FILE, (unsigned long long)derived);
        exit(EXIT_FAILURE);
    }
    rosaseed_L = derived / 2ULL + 2ULL;

    fprintf(stderr,
            "[RosaSeed] 3-step index metadata: BWT_SIZE=%llu  derived_text=%llu  L=%llu\n",
            (unsigned long long)BWT_SIZE_REFERENCE_SIZE,
            (unsigned long long)derived,
            (unsigned long long)rosaseed_L);
}
int64_t sentinel_index = -1;

typedef struct { void *addr; size_t len; } MmapRegion;
#define MAX_MMAP_REGIONS 8
static MmapRegion g_mmap_regions[MAX_MMAP_REGIONS];
static int        g_n_mmap_regions = 0;

static void register_mmap(void *addr, size_t len) {
    if (g_n_mmap_regions < MAX_MMAP_REGIONS) {
        g_mmap_regions[g_n_mmap_regions].addr = addr;
        g_mmap_regions[g_n_mmap_regions].len  = len;
        g_n_mmap_regions++;
    }
}

void unmap_all_index_regions(void) {
    for (int i = 0; i < g_n_mmap_regions; ++i) {
        if (g_mmap_regions[i].addr && g_mmap_regions[i].addr != MAP_FAILED)
            munmap(g_mmap_regions[i].addr, g_mmap_regions[i].len);
        g_mmap_regions[i].addr = NULL;
        g_mmap_regions[i].len  = 0;
    }
    g_n_mmap_regions = 0;
}

static void *mmap_file_populate(const char *path,
                                 size_t      skip_bytes,
                                 size_t      data_bytes,
                                 const char *label,
                                 double     *elapsed_out)
{
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    int fd = open(path, O_RDONLY);
    if (fd < 0) { perror(path); exit(EXIT_FAILURE); }

    {
        struct stat st;
        if (fstat(fd, &st) != 0) { perror("fstat"); exit(EXIT_FAILURE); }
        size_t need = skip_bytes + data_bytes;
        if ((size_t)st.st_size < need) {
            fprintf(stderr,
                "[FATAL] %s is %llu bytes but %s needs %llu "
                "(%llu header/offset + %llu data).\n"
                "        The file is short, so the index is incomplete or was truncated by\n"
                "        an interrupted write. Rebuild it; do not align against it.\n",
                path, (unsigned long long)st.st_size, label,
                (unsigned long long)need,
                (unsigned long long)skip_bytes, (unsigned long long)data_bytes);
            exit(EXIT_FAILURE);
        }
    }

    long   page_sz   = sysconf(_SC_PAGESIZE);
    size_t align_off = skip_bytes & ~((size_t)(page_sz - 1));
    size_t extra     = skip_bytes - align_off;
    size_t map_len   = data_bytes + extra;

    void *map = mmap(NULL, map_len,
                     PROT_READ,
                     MAP_SHARED | MAP_POPULATE,
                     fd, (off_t)align_off);
    close(fd);

    if (map == MAP_FAILED) {
        perror("mmap"); exit(EXIT_FAILURE);
    }

    madvise(map, map_len, MADV_SEQUENTIAL | MADV_WILLNEED);
    register_mmap(map, map_len);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) +
                     (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    if (elapsed_out) *elapsed_out = elapsed;

    fprintf(stderr, "[LOAD] %-28s  %6.2f GiB  %5.2f s  (%4.1f GiB/s)\n",
            label,
            (double)data_bytes / (1024.0*1024.0*1024.0),
            elapsed,
            elapsed > 0 ? (double)data_bytes/(1024.0*1024.0*1024.0)/elapsed : 0.0);

    return (uint8_t *)map + extra;
}

typedef struct {
    const char *path;
    size_t      skip_bytes;
    size_t      data_bytes;
    const char *label;
    void      **dest_ptr;
    int         done;
    double      elapsed_sec;
} MmapTask;

static void *mmap_worker(void *arg)
{
    MmapTask *t = (MmapTask *)arg;
    double elapsed = 0.0;
    void *addr = mmap_file_populate(t->path, t->skip_bytes, t->data_bytes,
                                    t->label, &elapsed);
    *(t->dest_ptr) = addr;
    t->elapsed_sec = elapsed;
    t->done = 1;
    return NULL;
}

static uint64_t read_C_vector(FILE *fp, uint64_t *Cout)
{
    for (int i = 0; i < ALPHABET_SIZE; ++i) {
        if (fscanf(fp, "%llu", (unsigned long long*)&c_vec[i]) != 1) {
            fprintf(stderr, "C-vector read error at col %d\n", i);
            exit(1);
        }
    }
    c_vec[ALPHABET_SIZE] = BWT_SIZE_REFERENCE_SIZE;
    return 0;
}

static uint64_t load_occ_full_binary_3step_mmap(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); exit(EXIT_FAILURE); }

    rs3_occ_full_header_t hdr;
    if (fread(&hdr, sizeof(hdr), 1, f) != 1) {
        fprintf(stderr, "Error: failed to read 3-step OCC full header\n");
        exit(EXIT_FAILURE);
    }
    fclose(f);

    if (hdr.magic != RS3_OCC_MAGIC ||
        hdr.version != RS3_OCC_VERSION ||
        hdr.occ_interval != OCC_INTERVAL ||
        hdr.alphabet_size != ALPHABET_SIZE) {
        fprintf(stderr, "Error: 3-step OCC full binary metadata mismatch\n");
        exit(EXIT_FAILURE);
    }

    uint64_t expected_blocks =
        hdr.bwt_len_total_with_dollar / OCC_INTERVAL + 1;
    if (hdr.num_blocks != expected_blocks) {
        fprintf(stderr,
            "Error: 3-step OCC block mismatch: header=%llu expected=%llu\n",
            (unsigned long long)hdr.num_blocks,
            (unsigned long long)expected_blocks);
        exit(EXIT_FAILURE);
    }

    size_t body_bytes = hdr.num_blocks * sizeof(cp_occ32_t);

    void *mapped = mmap_file_populate(path,
                                      sizeof(hdr),
                                      body_bytes,
                                      "cp_occ (mmap+MAP_POPULATE)",
                                      NULL);

    if (cp_occ) { _mm_free(cp_occ); cp_occ = NULL; }
    cp_occ = (cp_occ32_t *)mapped;

    sentinel_index = hdr.sentinel_index;

    fprintf(stderr,
        "3-step OCC loaded: bwt_non_dollar=%llu total=%llu "
        "blocks=%llu sentinel=%lld\n",
        (unsigned long long)hdr.bwt_len_non_dollar,
        (unsigned long long)hdr.bwt_len_total_with_dollar,
        (unsigned long long)hdr.num_blocks,
        (long long)hdr.sentinel_index);

    return hdr.bwt_len_non_dollar;
}

void load_bwt_data_structures(void)
{
    struct timespec wall_t0, wall_t1;
    clock_gettime(CLOCK_MONOTONIC, &wall_t0);

    fprintf(stderr, "\n[LOAD] Starting parallel 3-step mmap index load (MAP_POPULATE)...\n");

    {
        FILE *fc = fopen(C_VEC_FILE, "r");
        if (!fc) { perror("open C-vector"); exit(1); }
        read_C_vector(fc, c_vec);
        fclose(fc);
    }

    const size_t sa_n  = (size_t)SA_SAMPLED_SIZE;
    const size_t ref_n = (size_t)REF64_REFERENCE_SIZE;

    MmapTask task_sa_ls = {
        .path       = SA_LS_WORD_BIN_FILE,
        .skip_bytes = 0,
        .data_bytes = sa_n * sizeof(uint32_t),
        .label      = "sa_ls_word (mmap)",
        .dest_ptr   = (void **)&sa_ls_word,
        .done       = 0,
    };
    MmapTask task_sa_ms = {
        .path       = SA_MSB_BIT_BIN_FILE,
        .skip_bytes = 0,
        .data_bytes = sa_n * sizeof(uint8_t),
        .label      = "sa_ms_byte (mmap)",
        .dest_ptr   = (void **)&sa_ms_byte,
        .done       = 0,
    };
    MmapTask task_jt = {
        .path       = JUMP_TABLE_FILE,
        .skip_bytes = 0,
        .data_bytes = (size_t)JUMP_TABLE_ENTRIES * sizeof(uint64_t),
        .label      = "jump_pointers (mmap)",
        .dest_ptr   = (void **)&jump_pointers,
        .done       = 0,
    };
    MmapTask task_ref = {
        .path       = REFERENCE_GENOME_FILE,
        .skip_bytes = 0,
        .data_bytes = ref_n * sizeof(uint8_t),
        .label      = "ref_64 (mmap)",
        .dest_ptr   = (void **)&ref_64,
        .done       = 0,
    };

    free(sa_ls_word);        sa_ls_word    = NULL;
    free(sa_ms_byte);        sa_ms_byte    = NULL;
    free(jump_pointers);     jump_pointers = NULL;
    if (ref_64) { _mm_free(ref_64); ref_64 = NULL; }

    pthread_t thr_sa_ls, thr_sa_ms, thr_jt, thr_ref;
    pthread_create(&thr_sa_ls, NULL, mmap_worker, &task_sa_ls);
    pthread_create(&thr_sa_ms, NULL, mmap_worker, &task_sa_ms);
    pthread_create(&thr_jt,    NULL, mmap_worker, &task_jt);
    pthread_create(&thr_ref,   NULL, mmap_worker, &task_ref);

    uint64_t bwt_len = load_occ_full_binary_3step_mmap(OCC_BIN_FILE);
    fprintf(stderr, "BWT(non-$) length = %llu, OCC interval = %d\n",
            (unsigned long long)bwt_len, OCC_INTERVAL);

    pthread_join(thr_sa_ls, NULL);
    pthread_join(thr_sa_ms, NULL);
    pthread_join(thr_jt,    NULL);
    pthread_join(thr_ref,   NULL);

    if (!task_sa_ls.done || !task_sa_ms.done ||
        !task_jt.done    || !task_ref.done) {
        fprintf(stderr, "[ERROR] One or more 3-step mmap threads failed\n");
        exit(EXIT_FAILURE);
    }

    {
        int64_t sentinel_from_occ = sentinel_index;
        int64_t sentinel_from_sa  = -1;
        for (size_t i = 0; i < sa_n; ++i) {
            if (sa_ls_word[i] == 0 && sa_ms_byte[i] == 0) {
                sentinel_from_sa = (int64_t)((uint64_t)i << SA_COMPRESSION_FACTOR_POWER);
                break;
            }
        }
        if (sentinel_from_sa >= 0 && sentinel_from_sa != sentinel_from_occ) {
            fprintf(stderr, "ERROR: sentinel mismatch OCC=%lld SA=%lld\n",
                    (long long)sentinel_from_occ, (long long)sentinel_from_sa);
            exit(EXIT_FAILURE);
        }
        sentinel_index = sentinel_from_occ;
        fprintf(stderr,
            "3-step SA loaded: %zu sampled entries CF=%d sentinel=%lld\n",
            sa_n, 1 << SA_COMPRESSION_FACTOR_POWER, (long long)sentinel_index);
    }

    if (sentinel_index < 0) {
        fprintf(stderr, "ERROR: sentinel_index not found\n");
        exit(EXIT_FAILURE);
    }

    {
        uint64_t counter_for_unique_jump = 0;
        for (uint64_t i = 0; i < JUMP_TABLE_ENTRIES; ++i)
            if (jump_pointers[i] & (1ULL << 63))
                ++counter_for_unique_jump;
        fprintf(stderr,
            "3-step JT loaded: %llu entries, unique=%llu\n",
            (unsigned long long)JUMP_TABLE_ENTRIES,
            (unsigned long long)counter_for_unique_jump);
    }

    clock_gettime(CLOCK_MONOTONIC, &wall_t1);
    double wall_elapsed = (wall_t1.tv_sec  - wall_t0.tv_sec) +
                          (wall_t1.tv_nsec - wall_t0.tv_nsec) * 1e-9;

    fprintf(stderr,
        "\n[LOAD] All 3-step structures mmap'd in %.2f sec wall time\n"
        "       (second run will be faster — pages remain in page cache)\n\n",
        wall_elapsed);
}

static uint64_t load_occ_full_binary_3step(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); exit(EXIT_FAILURE); }
    rs3_occ_full_header_t hdr;
    if (fread(&hdr, sizeof(hdr), 1, f) != 1) {
        fprintf(stderr, "Error: failed to read 3-step OCC full header\n");
        exit(EXIT_FAILURE);
    }
    if (hdr.magic != RS3_OCC_MAGIC || hdr.version != RS3_OCC_VERSION ||
        hdr.occ_interval != OCC_INTERVAL || hdr.alphabet_size != ALPHABET_SIZE) {
        fprintf(stderr, "Error: 3-step OCC full binary metadata mismatch\n");
        exit(EXIT_FAILURE);
    }
    uint64_t expected_blocks =
        hdr.bwt_len_total_with_dollar / OCC_INTERVAL + 1;
    if (hdr.num_blocks != expected_blocks) {
        fprintf(stderr, "Error: 3-step OCC block mismatch\n");
        exit(EXIT_FAILURE);
    }
    size_t got = fread(cp_occ, sizeof(cp_occ32_t), hdr.num_blocks, f);
    if (got != hdr.num_blocks) {
        fprintf(stderr, "Error: cp_occ 3-step read mismatch\n");
        exit(EXIT_FAILURE);
    }
    fclose(f);
    sentinel_index = hdr.sentinel_index;
    return hdr.bwt_len_non_dollar;
}

static void load_sa_binary_3step(void)
{
    FILE *f32 = fopen(SA_LS_WORD_BIN_FILE, "rb");
    FILE *f8  = fopen(SA_MSB_BIT_BIN_FILE, "rb");
    if (!f32) { perror(SA_LS_WORD_BIN_FILE); exit(EXIT_FAILURE); }
    if (!f8)  { perror(SA_MSB_BIT_BIN_FILE); exit(EXIT_FAILURE); }
    const size_t sa_n = (size_t)SA_SAMPLED_SIZE;
    size_t r32 = fread(sa_ls_word, sizeof(uint32_t), sa_n, f32);
    size_t r8  = fread(sa_ms_byte, sizeof(uint8_t),  sa_n, f8);
    if (r32 != sa_n || r8 != sa_n) {
        fprintf(stderr, "SA binary read mismatch\n"); exit(EXIT_FAILURE);
    }
    fclose(f32); fclose(f8);
}
