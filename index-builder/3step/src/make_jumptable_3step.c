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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <time.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>

#define ALPHABET_SIZE  64
#define OCC_INTERVAL   32
#define KMER_NT        15
#define KMER_SYMS      5
#define SYM_BITS       6
#define SYM_MASK       0x3Fu

#define RS3_OCC_MAGIC  0x5253334F43434655ULL

typedef struct {
    uint32_t cp_count[ALPHABET_SIZE];
    uint32_t one_hot [ALPHABET_SIZE];
} cp_occ32_t;

typedef struct {
    uint64_t magic;
    uint32_t version;
    uint32_t occ_interval;
    uint32_t alphabet_size;
    uint32_t reserved;
    uint64_t bwt_len_non_dollar;
    uint64_t bwt_len_total_with_dollar;
    uint64_t num_blocks;
    int64_t  sentinel_index;
} rs3_occ_full_header_t;

_Static_assert(sizeof(rs3_occ_full_header_t) == 56,
               "header must be 56 bytes - keep in sync with src/rosaseed_3step/file_dec.h");
_Static_assert(sizeof(cp_occ32_t) == 512,
               "cp_occ block must be 512 bytes: 64 counts + 64 bitmaps, 4 bytes each");

static cp_occ32_t *blocks  = NULL;
static void       *occ_map = NULL;
static size_t      occ_map_len = 0;
static uint64_t    C[ALPHABET_SIZE + 1];
static uint64_t    N;
static uint64_t    Nblocks;

static uint32_t   *sa_ls = NULL;
static uint8_t    *sa_ms = NULL;

static inline uint64_t rank_excl(int sym, uint64_t i)
{
    if (i == 0) return 0ULL;
    uint64_t pos = i - 1;
    uint64_t blk = pos >> 5;
    uint32_t off = (uint32_t)(pos & 31u);
    return (uint64_t)blocks[blk].cp_count[sym]
         + (uint64_t)__builtin_popcount(blocks[blk].one_hot[sym] >> (31u - off));
}

static inline uint64_t get_sa(uint64_t row)
{
    return ((uint64_t)sa_ms[row] << 32) | (uint64_t)sa_ls[row];
}

/* jump-table entry: bit 63 = width 1; bits 62..34 = width (29 bits); bits 32..0 = SA start (33 bits) */
#define JT_LO_BITS    33
#define JT_DIFF_BITS  29
#define JT_LO_MAX     ((1ULL << JT_LO_BITS)   - 1ULL)
#define JT_DIFF_MAX   ((1ULL << JT_DIFF_BITS) - 1ULL)

static uint64_t g_max_diff_seen = 0;
static uint64_t g_max_lo_seen   = 0;

static inline uint64_t encode_jp(uint64_t lo, uint64_t hi)
{
    uint64_t diff = hi - lo;

    if (diff == 0) return 0ULL;

    if (diff > g_max_diff_seen) g_max_diff_seen = diff;
    if (lo   > g_max_lo_seen)   g_max_lo_seen   = lo;

    if (diff == 1) {
        uint64_t sa = get_sa(lo);
        if (sa > JT_LO_MAX) {
            fprintf(stderr,
                "\n[FATAL] SA value %llu exceeds the %d-bit field (max %llu).\n"
                "        BWT length is >= 2^%d; this reference is too large.\n",
                (unsigned long long)sa, JT_LO_BITS,
                (unsigned long long)JT_LO_MAX, JT_LO_BITS);
            exit(EXIT_FAILURE);
        }
        return (1ULL << 63) | (sa & 0x1FFFFFFFFULL);
    }

    if (diff > JT_DIFF_MAX) {
        fprintf(stderr,
            "\n[FATAL] interval width %llu exceeds the %d-bit diff field (max %llu).\n"
            "        Encoding it would set bit 63, and the aligner would decode this\n"
            "        entry as a UNIQUE seed at a bogus position.\n",
            (unsigned long long)diff, JT_DIFF_BITS,
            (unsigned long long)JT_DIFF_MAX);
        exit(EXIT_FAILURE);
    }

    if (lo > JT_LO_MAX) {
        fprintf(stderr,
            "\n[FATAL] interval start %llu exceeds the %d-bit lo field (max %llu).\n"
            "        BWT length is >= 2^%d; this reference is too large.\n",
            (unsigned long long)lo, JT_LO_BITS,
            (unsigned long long)JT_LO_MAX, JT_LO_BITS);
        exit(EXIT_FAILURE);
    }

    return lo | (diff << 34);
}

static void load_cp_occ(const char *path)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) { perror(path); exit(EXIT_FAILURE); }

    rs3_occ_full_header_t h;
    if (read(fd, &h, sizeof h) != (ssize_t)sizeof h) {
        fprintf(stderr, "[FATAL] %s: short read on the header\n", path);
        exit(EXIT_FAILURE);
    }
    if (h.magic != RS3_OCC_MAGIC) {
        fprintf(stderr,
            "[FATAL] %s: magic is 0x%016llX, expected 0x%016llX.\n"
            "        This is not a 3-step cp_occ file - a 2-step or 1-step index\n"
            "        cannot be used here.\n", path,
            (unsigned long long)h.magic, (unsigned long long)RS3_OCC_MAGIC);
        exit(EXIT_FAILURE);
    }
    if (h.alphabet_size != ALPHABET_SIZE || h.occ_interval != OCC_INTERVAL) {
        fprintf(stderr, "[FATAL] %s: alphabet %u / interval %u, expected %d / %d\n",
                path, h.alphabet_size, h.occ_interval, ALPHABET_SIZE, OCC_INTERVAL);
        exit(EXIT_FAILURE);
    }

    N       = h.bwt_len_total_with_dollar;
    Nblocks = h.num_blocks;

    struct stat st;
    if (fstat(fd, &st) != 0) { perror("fstat"); exit(EXIT_FAILURE); }
    size_t want = sizeof(rs3_occ_full_header_t) + (size_t)Nblocks * sizeof(cp_occ32_t);
    if ((size_t)st.st_size != want) {
        fprintf(stderr,
            "[FATAL] %s is %zu bytes, expected %zu (56-byte header + %" PRIu64
            " blocks x 512).\n        A truncated file here would silently produce a\n"
            "        wrong jump table.\n", path, (size_t)st.st_size, want, Nblocks);
        exit(EXIT_FAILURE);
    }
    if (Nblocks != N / OCC_INTERVAL + 1) {
        fprintf(stderr, "[FATAL] %s: num_blocks %" PRIu64 " but N/%d+1 = %" PRIu64 "\n",
                path, Nblocks, OCC_INTERVAL, N / OCC_INTERVAL + 1);
        exit(EXIT_FAILURE);
    }

    occ_map_len = want;
    occ_map = mmap(NULL, occ_map_len, PROT_READ, MAP_PRIVATE, fd, 0);
    if (occ_map == MAP_FAILED) { perror("mmap cp_occ"); exit(EXIT_FAILURE); }
    close(fd);
    blocks = (cp_occ32_t *)((char *)occ_map + sizeof(rs3_occ_full_header_t));

    fprintf(stderr, "  cp_occ  : %" PRIu64 " blocks, N = %" PRIu64 " (%.1f GiB, mmap'd)\n",
            Nblocks, N, want / 1073741824.0);
}

static void load_c_vector(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(EXIT_FAILURE); }
    for (int i = 0; i < ALPHABET_SIZE; i++) {
        if (fscanf(f, "%" SCNu64, &C[i]) != 1) {
            fprintf(stderr, "[FATAL] %s: expected %d values, got %d\n",
                    path, ALPHABET_SIZE, i);
            exit(EXIT_FAILURE);
        }
    }
    fclose(f);
    C[ALPHABET_SIZE] = N;
    if (C[0] != 0)
        fprintf(stderr, "  warning: C[0] is %" PRIu64 ", normally 0\n", C[0]);
    for (int i = 1; i <= ALPHABET_SIZE; i++) {
        if (C[i] < C[i - 1]) {
            fprintf(stderr, "[FATAL] %s: C[] is not non-decreasing at %d\n", path, i);
            exit(EXIT_FAILURE);
        }
    }
    fprintf(stderr, "  c_vector: %d prefix sums, C[%d] = %" PRIu64 "\n",
            ALPHABET_SIZE, ALPHABET_SIZE, C[ALPHABET_SIZE]);
}

static void *load_file(const char *path, size_t expect_bytes, const char *label)
{
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); exit(EXIT_FAILURE); }
    if (fseek(f, 0, SEEK_END) != 0) { perror("fseek"); exit(EXIT_FAILURE); }
    long sz = ftell(f);
    rewind(f);
    if ((size_t)sz != expect_bytes) {
        fprintf(stderr, "[FATAL] %s is %ld bytes, expected %zu\n", path, sz, expect_bytes);
        exit(EXIT_FAILURE);
    }
    void *p = malloc(expect_bytes);
    if (!p) { fprintf(stderr, "[FATAL] out of memory for %s (%.1f GiB)\n",
                      label, expect_bytes / 1073741824.0); exit(EXIT_FAILURE); }
    if (fread(p, 1, expect_bytes, f) != expect_bytes) {
        fprintf(stderr, "[FATAL] %s: short read\n", path); exit(EXIT_FAILURE);
    }
    fclose(f);
    fprintf(stderr, "  %-8s: %.1f GiB\n", label, expect_bytes / 1073741824.0);
    return p;
}

int main(int argc, char **argv)
{
    if (argc != 6) {
        fprintf(stderr,
            "\nUsage: %s <cp_occ_full_3step.bin> <sa_ls_word_cf1.bin>"
            " <sa_ms_byte_cf1.bin> <c_vector.txt> <out_dir>\n\n"
            "  cp_occ_full_3step.bin  3-step OCC file (56-byte header, 512-byte blocks)\n"
            "  sa_ls_word_cf1.bin     lower 32 bits of SA, CF=1\n"
            "  sa_ms_byte_cf1.bin     bits 32-39 of SA, CF=1\n"
            "  c_vector.txt           %d whitespace-separated C[] prefix sums\n"
            "  out_dir                writes jumptable_15nt.bin\n\n"
            "15 nt is the only supported length: it is exactly 5 base-64 symbols of\n"
            "3 bases. 14 and 16 nt are not whole numbers of symbols.\n\n",
            argv[0], ALPHABET_SIZE);
        return EXIT_FAILURE;
    }

    fprintf(stderr, "== make_jumptable_3step ==\n");
    load_cp_occ(argv[1]);
    load_c_vector(argv[4]);

    sa_ls = (uint32_t *)load_file(argv[2], (size_t)N * sizeof(uint32_t), "sa_ls");
    sa_ms = (uint8_t  *)load_file(argv[3], (size_t)N * sizeof(uint8_t),  "sa_ms");

    char out_path[4096];
    snprintf(out_path, sizeof out_path, "%s/jumptable_%dnt.bin", argv[5], KMER_NT);
    FILE *fout = fopen(out_path, "wb");
    if (!fout) { perror(out_path); exit(EXIT_FAILURE); }

    const uint64_t total = 1ULL << (2 * KMER_NT);
    fprintf(stderr, "  entries : %" PRIu64 " (%.1f GiB output)\n",
            total, total * 8.0 / 1073741824.0);

#define WBUF (1u << 20)
    uint64_t *buf = (uint64_t *)malloc((size_t)WBUF * sizeof(uint64_t));
    if (!buf) { perror("malloc write buffer"); exit(EXIT_FAILURE); }

    uint64_t n_buf = 0, written = 0;
    uint64_t cnt_unique = 0, cnt_multi = 0, cnt_none = 0;
    clock_t t0 = clock();

    for (uint64_t idx = 0; idx < total; idx++) {

        uint64_t lo = 0, hi = N;

        for (int j = 0; j < KMER_SYMS && lo < hi; j++) {
            int sym = (int)((idx >> (SYM_BITS * j)) & SYM_MASK);
            lo = C[sym] + rank_excl(sym, lo);
            hi = C[sym] + rank_excl(sym, hi);
        }

        uint64_t diff = hi - lo;
        if      (diff == 0) cnt_none++;
        else if (diff == 1) cnt_unique++;
        else                cnt_multi++;

        buf[n_buf++] = encode_jp(lo, hi);
        if (n_buf == WBUF) {
            if (fwrite(buf, sizeof(uint64_t), n_buf, fout) != n_buf) {
                fprintf(stderr, "\n[FATAL] short write to %s\n", out_path);
                exit(EXIT_FAILURE);
            }
            written += n_buf; n_buf = 0;
            if ((written & ((64u << 20) - 1)) == 0) {
                double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
                fprintf(stderr, "\r  k=%d  %5.1f%%  (%.0fs)  unique=%.1f%%  none=%.1f%%   ",
                        KMER_NT, 100.0 * written / total, el,
                        100.0 * cnt_unique / written, 100.0 * cnt_none / written);
            }
        }
    }
    if (n_buf > 0) {
        if (fwrite(buf, sizeof(uint64_t), n_buf, fout) != n_buf) {
            fprintf(stderr, "\n[FATAL] short write to %s\n", out_path);
            exit(EXIT_FAILURE);
        }
        written += n_buf;
    }
    if (fclose(fout) != 0) { perror("fclose"); exit(EXIT_FAILURE); }
    free(buf);

    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "\r  k=%d  100.0%%  done in %.1fs                                  \n",
            KMER_NT, el);
    fprintf(stderr, "  entries : %" PRIu64 "\n", written);
    fprintf(stderr, "  unique  : %" PRIu64 " (%.2f%%)\n", cnt_unique, 100.0*cnt_unique/written);
    fprintf(stderr, "  multi   : %" PRIu64 " (%.2f%%)\n", cnt_multi,  100.0*cnt_multi/written);
    fprintf(stderr, "  absent  : %" PRIu64 " (%.2f%%)\n", cnt_none,   100.0*cnt_none/written);
    fprintf(stderr, "  max lo  : %llu (field max %llu)\n",
            (unsigned long long)g_max_lo_seen, (unsigned long long)JT_LO_MAX);
    fprintf(stderr, "  max diff: %llu (field max %llu)\n",
            (unsigned long long)g_max_diff_seen, (unsigned long long)JT_DIFF_MAX);

    if (written != total) {
        fprintf(stderr, "[FATAL] wrote %" PRIu64 " entries, expected %" PRIu64 "\n",
                written, total);
        return EXIT_FAILURE;
    }

    free(sa_ls); free(sa_ms);
    if (occ_map) munmap(occ_map, occ_map_len);
    fprintf(stderr, "  wrote %s\n", out_path);
    return EXIT_SUCCESS;
}
