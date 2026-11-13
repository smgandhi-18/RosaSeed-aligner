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
#include <stdint.h>
#include <string.h>
#include <errno.h>
#include <time.h>

#define ALPHABET_SIZE  16
#define OCC_INTERVAL   32

#define RS_OCC_MAGIC   0x52534F434346554CULL

typedef struct {
    uint32_t cp_count[16];
    uint32_t one_hot[16];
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
    uint64_t reserved2;
} rs_occ_full_header_t;

_Static_assert(sizeof(rs_occ_full_header_t) == 64,
               "header must be 64 bytes — keep in sync with file_dec.h");
_Static_assert(sizeof(cp_occ32_t) == 128,
               "cp_occ block must be exactly 2 cache lines");

static cp_occ32_t *blocks = NULL;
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
                "        BWT length is >= 2^%d; this reference is too large.\n"
                "        See README, 'Genome size limits'.\n",
                (unsigned long long)sa, JT_LO_BITS,
                (unsigned long long)JT_LO_MAX, JT_LO_BITS);
            exit(EXIT_FAILURE);
        }
        return (1ULL << 63) | (sa & 0x1FFFFFFFFULL);
    }

    if (diff > JT_DIFF_MAX) {
        fprintf(stderr,
            "\n[FATAL] interval width %llu exceeds the %d-bit diff field (max %llu).\n"
            "        Encoding it would set bit 63, and the aligner would decode\n"
            "        this entry as a UNIQUE seed at a bogus position.\n"
            "        Use a longer k-mer (-j 15 / -j 16) or widen the diff field.\n",
            (unsigned long long)diff, JT_DIFF_BITS,
            (unsigned long long)JT_DIFF_MAX);
        exit(EXIT_FAILURE);
    }

    if (lo > JT_LO_MAX) {
        fprintf(stderr,
            "\n[FATAL] interval start %llu exceeds the %d-bit lo field (max %llu).\n"
            "        BWT length is >= 2^%d; this reference is too large.\n"
            "        See README, 'Genome size limits'.\n",
            (unsigned long long)lo, JT_LO_BITS,
            (unsigned long long)JT_LO_MAX, JT_LO_BITS);
        exit(EXIT_FAILURE);
    }

    return lo | (diff << 34);
}

static void make_table_14(const char *out_path)
{
    const uint64_t total = 268435456ULL;
    g_max_diff_seen = 0;
    g_max_lo_seen   = 0;

    FILE *fout = fopen(out_path, "wb");
    if (!fout) { perror(out_path); exit(EXIT_FAILURE); }

    const size_t WBUF = 1u << 20;
    uint64_t *buf = (uint64_t *)malloc(WBUF * sizeof(uint64_t));
    if (!buf) { perror("malloc"); exit(EXIT_FAILURE); }

    uint64_t n_buf = 0, written = 0;
    uint64_t cnt_unique = 0, cnt_multi = 0, cnt_none = 0;
    clock_t t0 = clock();

    for (uint64_t idx = 0; idx < total; idx++) {

        uint64_t lo = 0, hi = N;

        for (int j = 0; j < 7 && lo < hi; j++) {
            int sym = (int)((idx >> (4u * j)) & 0xFu);
            lo = C[sym] + rank_excl(sym, lo);
            hi = C[sym] + rank_excl(sym, hi);
        }

        uint64_t diff = hi - lo;
        if      (diff == 0) cnt_none++;
        else if (diff == 1) cnt_unique++;
        else                cnt_multi++;

        buf[n_buf++] = encode_jp(lo, hi);
        if (n_buf == WBUF) {
            fwrite(buf, sizeof(uint64_t), n_buf, fout);
            written += n_buf; n_buf = 0;
            if ((written & ((64u << 20) - 1)) == 0) {
                double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
                fprintf(stderr, "\r  k=14  %5.1f%%  (%.0fs)  "
                                "unique=%.1f%%  none=%.1f%%",
                        100.0*written/total, el,
                        100.0*cnt_unique/written,
                        100.0*cnt_none/written);
            }
        }
    }
    if (n_buf > 0) { fwrite(buf, sizeof(uint64_t), n_buf, fout); written += n_buf; }
    fclose(fout); free(buf);

    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr, "\r  k=14  100.0%%  done in %.1fs                            \n", el);
    fprintf(stderr, "  entries  : %llu\n",  (unsigned long long)written);
    fprintf(stderr, "  unique   : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_unique, 100.0*cnt_unique/(double)total);
    fprintf(stderr, "  multi    : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_multi,  100.0*cnt_multi/(double)total);
    fprintf(stderr, "  none     : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_none,   100.0*cnt_none/(double)total);
    fprintf(stderr, "  max diff : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_diff_seen,
            100.0 * (double)g_max_diff_seen / (double)JT_DIFF_MAX,
            (unsigned long long)JT_DIFF_MAX);
    fprintf(stderr, "  max lo   : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_lo_seen,
            100.0 * (double)g_max_lo_seen / (double)JT_LO_MAX,
            (unsigned long long)JT_LO_MAX);
    fprintf(stderr, "  output   : %s  (%.2f GiB)\n",
            out_path, (double)(written*8)/1073741824.0);
}

static void make_table_15(const char *out_path)
{
    const uint64_t total = 1073741824ULL;
    g_max_diff_seen = 0;
    g_max_lo_seen   = 0;

    FILE *fout = fopen(out_path, "wb");
    if (!fout) { perror(out_path); exit(EXIT_FAILURE); }

    const size_t WBUF = 1u << 20;
    uint64_t *buf = (uint64_t *)malloc(WBUF * sizeof(uint64_t));
    if (!buf) { perror("malloc"); exit(EXIT_FAILURE); }

    uint64_t n_buf = 0, written = 0;
    uint64_t cnt_unique = 0, cnt_multi = 0, cnt_none = 0;
    clock_t t0 = clock();

    for (uint64_t idx = 0; idx < total; idx++) {

        int b14 = (int)(idx & 3u);
        int sym_lo = 4 * b14;
        uint64_t lo = C[sym_lo];
        uint64_t hi = (sym_lo + 4 < ALPHABET_SIZE) ? C[sym_lo + 4] : N;

        for (int j = 0; j < 7 && lo < hi; j++) {
            int b_right = (int)((idx >> (2u + 4u*j)) & 3u);
            int b_left  = (int)((idx >> (4u + 4u*j)) & 3u);
            int sym = 4 * b_left + b_right;
            lo = C[sym] + rank_excl(sym, lo);
            hi = C[sym] + rank_excl(sym, hi);
        }

        uint64_t diff = hi - lo;
        if      (diff == 0) cnt_none++;
        else if (diff == 1) cnt_unique++;
        else                cnt_multi++;

        buf[n_buf++] = encode_jp(lo, hi);
        if (n_buf == WBUF) {
            fwrite(buf, sizeof(uint64_t), n_buf, fout);
            written += n_buf; n_buf = 0;
            if ((written & ((64u << 20) - 1)) == 0) {
                double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
                fprintf(stderr, "\r  k=15  %5.1f%%  (%.0fs)  "
                                "unique=%.1f%%  none=%.1f%%",
                        100.0*written/total, el,
                        100.0*cnt_unique/written,
                        100.0*cnt_none/written);
            }
        }
    }
    if (n_buf > 0) { fwrite(buf, sizeof(uint64_t), n_buf, fout); written += n_buf; }
    fclose(fout); free(buf);

    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr, "\r  k=15  100.0%%  done in %.1fs                            \n", el);
    fprintf(stderr, "  entries  : %llu\n",  (unsigned long long)written);
    fprintf(stderr, "  unique   : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_unique, 100.0*cnt_unique/(double)total);
    fprintf(stderr, "  multi    : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_multi,  100.0*cnt_multi/(double)total);
    fprintf(stderr, "  none     : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_none,   100.0*cnt_none/(double)total);
    fprintf(stderr, "  max diff : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_diff_seen,
            100.0 * (double)g_max_diff_seen / (double)JT_DIFF_MAX,
            (unsigned long long)JT_DIFF_MAX);
    fprintf(stderr, "  max lo   : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_lo_seen,
            100.0 * (double)g_max_lo_seen / (double)JT_LO_MAX,
            (unsigned long long)JT_LO_MAX);
    fprintf(stderr, "  output   : %s  (%.2f GiB)\n",
            out_path, (double)(written*8)/1073741824.0);
}

static void make_table_16(const char *out_path)
{
    const uint64_t total = 4294967296ULL;
    g_max_diff_seen = 0;
    g_max_lo_seen   = 0;

    FILE *fout = fopen(out_path, "wb");
    if (!fout) { perror(out_path); exit(EXIT_FAILURE); }

    const size_t WBUF = 1u << 20;
    uint64_t *buf = (uint64_t *)malloc(WBUF * sizeof(uint64_t));
    if (!buf) { perror("malloc"); exit(EXIT_FAILURE); }

    uint64_t n_buf = 0, written = 0;
    uint64_t cnt_unique = 0, cnt_multi = 0, cnt_none = 0;
    clock_t t0 = clock();

    for (uint64_t idx = 0; idx < total; idx++) {

        uint64_t lo = 0, hi = N;

        for (int j = 0; j < 8 && lo < hi; j++) {
            int b_right = (int)((idx >> (4u * j))     & 3u);
            int b_left  = (int)((idx >> (4u * j + 2u)) & 3u);
            int sym = 4 * b_left + b_right;
            lo = C[sym] + rank_excl(sym, lo);
            hi = C[sym] + rank_excl(sym, hi);
        }

        uint64_t diff = hi - lo;
        if      (diff == 0) cnt_none++;
        else if (diff == 1) cnt_unique++;
        else                cnt_multi++;

        buf[n_buf++] = encode_jp(lo, hi);
        if (n_buf == WBUF) {
            fwrite(buf, sizeof(uint64_t), n_buf, fout);
            written += n_buf; n_buf = 0;
            if ((written & ((64u << 20) - 1)) == 0) {
                double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
                fprintf(stderr, "\r  k=16  %5.1f%%  (%.0fs)  "
                                "unique=%.1f%%  none=%.1f%%",
                        100.0*written/total, el,
                        100.0*cnt_unique/written,
                        100.0*cnt_none/written);
            }
        }
    }
    if (n_buf > 0) { fwrite(buf, sizeof(uint64_t), n_buf, fout); written += n_buf; }
    fclose(fout); free(buf);

    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr, "\r  k=16  100.0%%  done in %.1fs                            \n", el);
    fprintf(stderr, "  entries  : %llu\n",  (unsigned long long)written);
    fprintf(stderr, "  unique   : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_unique, 100.0*cnt_unique/(double)total);
    fprintf(stderr, "  multi    : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_multi,  100.0*cnt_multi/(double)total);
    fprintf(stderr, "  none     : %llu  (%.2f%%)\n",
            (unsigned long long)cnt_none,   100.0*cnt_none/(double)total);
    fprintf(stderr, "  max diff : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_diff_seen,
            100.0 * (double)g_max_diff_seen / (double)JT_DIFF_MAX,
            (unsigned long long)JT_DIFF_MAX);
    fprintf(stderr, "  max lo   : %llu  (%.2f%% of %llu limit)\n",
            (unsigned long long)g_max_lo_seen,
            100.0 * (double)g_max_lo_seen / (double)JT_LO_MAX,
            (unsigned long long)JT_LO_MAX);
    fprintf(stderr, "  output   : %s  (%.2f GiB)\n",
            out_path, (double)(written*8)/1073741824.0);
}

int main(int argc, char *argv[])
{
    if (argc < 6 || argc > 7) {
        fprintf(stderr,
            "\nUsage: %s <cp_occ_full.bin> <sa_ls_cf1.bin> <sa_ms_cf1.bin>"
            " <c_vector.txt> <out_dir> [k]\n\n"
            "  cp_occ_full.bin   2-step OCC file (24.9 GB, 16-alphabet blocks)\n"
            "  sa_ls_cf1.bin     lower 32 bits of SA, CF=1\n"
            "  sa_ms_cf1.bin     bits 32-39 of SA, CF=1\n"
            "  c_vector.txt      16 tab-separated C[] prefix sums\n"
            "  out_dir           output directory\n"
            "  k                 14, 15, 16, or 0/omit for all three\n\n"
            "Memory: ~54 GB  (cp_occ 24.9 + sa_ls 23.2 + sa_ms 5.8)\n\n"
            "Examples:\n"
            "  %s cp_occ_full.bin sa_ls_word_cf1.bin sa_ms_byte_cf1.bin"
            " c_vector.txt . 15\n"
            "  %s cp_occ_full.bin sa_ls_word_cf1.bin sa_ms_byte_cf1.bin"
            " c_vector.txt /data/index\n\n",
            argv[0], argv[0], argv[0]);
        return EXIT_FAILURE;
    }

    int k_only = (argc == 7) ? atoi(argv[6]) : 0;
    if (k_only != 0 && k_only != 14 && k_only != 15 && k_only != 16) {
        fprintf(stderr, "[ERROR] k must be 14, 15, 16, or 0\n");
        return EXIT_FAILURE;
    }

    fprintf(stderr, "Loading c_vector.txt ...\n");
    {
        FILE *f = fopen(argv[4], "r");
        if (!f) { perror(argv[4]); return EXIT_FAILURE; }
        for (int i = 0; i < ALPHABET_SIZE; i++) {
            if (fscanf(f, "%llu", (unsigned long long *)&C[i]) != 1) {
                fprintf(stderr, "[ERROR] c_vector read error at col %d\n", i);
                return EXIT_FAILURE;
            }
        }
        fclose(f);
    }
    fprintf(stderr, "  C[0]=%llu  C[4]=%llu  C[8]=%llu  C[12]=%llu\n",
            (unsigned long long)C[0],  (unsigned long long)C[4],
            (unsigned long long)C[8],  (unsigned long long)C[12]);

    fprintf(stderr, "Loading cp_occ_full.bin ...\n");
    {
        FILE *f = fopen(argv[1], "rb");
        if (!f) { perror(argv[1]); return EXIT_FAILURE; }

        rs_occ_full_header_t hdr;
        if (fread(&hdr, sizeof(hdr), 1, f) != 1) {
            fprintf(stderr, "[ERROR] header read failed\n"); return EXIT_FAILURE;
        }
        if (hdr.magic != RS_OCC_MAGIC) {
            fprintf(stderr, "[ERROR] bad magic — wrong file?\n"); return EXIT_FAILURE;
        }
        if (hdr.occ_interval != OCC_INTERVAL || hdr.alphabet_size != ALPHABET_SIZE) {
            fprintf(stderr, "[ERROR] metadata mismatch: occ_interval=%u alphabet=%u\n",
                    hdr.occ_interval, hdr.alphabet_size); return EXIT_FAILURE;
        }

        N       = hdr.bwt_len_total_with_dollar;
        Nblocks = hdr.num_blocks;
        C[ALPHABET_SIZE] = N;

        fprintf(stderr, "  N (bwt_total)     = %llu\n", (unsigned long long)N);
        fprintf(stderr, "  num_blocks        = %llu\n", (unsigned long long)Nblocks);
        fprintf(stderr, "  sentinel_index    = %lld\n", (long long)hdr.sentinel_index);

        blocks = (cp_occ32_t *)malloc(Nblocks * sizeof(cp_occ32_t));
        if (!blocks) { perror("malloc blocks"); return EXIT_FAILURE; }

        fprintf(stderr, "  reading %llu blocks (%.2f GB) ...\n",
                (unsigned long long)Nblocks,
                (double)(Nblocks * sizeof(cp_occ32_t)) / 1e9);

        if (fread(blocks, sizeof(cp_occ32_t), Nblocks, f) != Nblocks) {
            fprintf(stderr, "[ERROR] block read failed\n"); return EXIT_FAILURE;
        }
        fclose(f);
        fprintf(stderr, "  cp_occ loaded.\n");
    }

    uint64_t sa_n = N;
    fprintf(stderr, "\nLoading SA CF=1 (%llu entries, %.2f GB) ...\n",
            (unsigned long long)sa_n, (double)(sa_n * 5) / 1e9);

    sa_ls = (uint32_t *)malloc(sa_n * sizeof(uint32_t));
    sa_ms = (uint8_t  *)malloc(sa_n * sizeof(uint8_t));
    if (!sa_ls || !sa_ms) { perror("malloc SA"); return EXIT_FAILURE; }

    {
        FILE *f = fopen(argv[2], "rb");
        if (!f) { perror(argv[2]); return EXIT_FAILURE; }
        if (fread(sa_ls, sizeof(uint32_t), sa_n, f) != sa_n) {
            fprintf(stderr, "[ERROR] sa_ls read incomplete\n"); return EXIT_FAILURE;
        }
        fclose(f);
    }
    {
        FILE *f = fopen(argv[3], "rb");
        if (!f) { perror(argv[3]); return EXIT_FAILURE; }
        if (fread(sa_ms, sizeof(uint8_t), sa_n, f) != sa_n) {
            fprintf(stderr, "[ERROR] sa_ms read incomplete\n"); return EXIT_FAILURE;
        }
        fclose(f);
    }
    fprintf(stderr, "  SA CF=1 loaded.\n");

    const char *out_dir = argv[5];

    if (k_only == 0 || k_only == 14) {
        char path[4096];
        snprintf(path, sizeof(path), "%s/jumptable_14nt.bin", out_dir);
        fprintf(stderr, "\n[ k=14 ]  16^7 = 268,435,456 entries  →  2.0 GiB\n"
                        "  writing: %s\n", path);
        make_table_14(path);
    }

    if (k_only == 0 || k_only == 15) {
        char path[4096];
        snprintf(path, sizeof(path), "%s/jumptable_15nt.bin", out_dir);
        fprintf(stderr, "\n[ k=15 ]  4^15 = 1,073,741,824 entries  →  8.0 GiB\n"
                        "  writing: %s\n", path);
        make_table_15(path);
    }

    if (k_only == 0 || k_only == 16) {
        char path[4096];
        snprintf(path, sizeof(path), "%s/jumptable_16nt.bin", out_dir);
        fprintf(stderr, "\n[ k=16 ]  4^16 = 4,294,967,296 entries  →  32.0 GiB\n"
                        "  writing: %s\n", path);
        make_table_16(path);
    }

    free(blocks); free(sa_ls); free(sa_ms);
    fprintf(stderr, "\nAll done.\n");
    return EXIT_SUCCESS;
}
