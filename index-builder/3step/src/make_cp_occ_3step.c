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
#include <ctype.h>
#include <string.h>

#define OCC_INTERVAL 32
#define ALPHABET_SIZE 64

#define RS3_OCC_MAGIC   0x5253334F43434655ULL
#define RS3_OCC_VERSION 1

typedef struct __attribute__((aligned(64))) {
    uint32_t cp_count[ALPHABET_SIZE];
    uint32_t one_hot[ALPHABET_SIZE];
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
    int64_t sentinel_index;
} rs3_occ_full_header_t;

static int base64_val(int c)
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'Z') return 10 + (c - 'A');
    if (c >= 'a' && c <= 'z') return 36 + (c - 'a');
    if (c == '{') return 62;
    if (c == '}') return 63;
    if (c == '$' || c == '\0') return 64;
    return -1;
}

static uint64_t count_bwt_symbols(const char *bwt_path, int64_t *sentinel_index)
{
    FILE *f = fopen(bwt_path, "r");
    if (!f) {
        perror(bwt_path);
        exit(EXIT_FAILURE);
    }

    uint64_t total = 0;
    uint64_t non_dollar = 0;
    int c;

    *sentinel_index = -1;

    while ((c = fgetc(f)) != EOF) {
        if (isspace((unsigned char)c) || c == '>') continue;

        int v = base64_val(c);
        if (v < 0) {
            fprintf(stderr, "Warning: invalid BWT symbol '%c' ignored\n", c);
            continue;
        }

        if (v == 64) {
            *sentinel_index = (int64_t)total;
        } else {
            non_dollar++;
        }

        total++;
    }

    fclose(f);

    if (*sentinel_index < 0) {
        fprintf(stderr, "[ERROR] Sentinel '$' not found in BWT file\n");
        exit(EXIT_FAILURE);
    }

    return non_dollar;
}

static void build_cp_count_from_bwt(
    const char *bwt_path,
    cp_occ32_t *cp_occ,
    uint64_t num_blocks)
{
    FILE *f = fopen(bwt_path, "r");
    if (!f) { perror(bwt_path); exit(EXIT_FAILURE); }

    uint64_t running[ALPHABET_SIZE];
    memset(running, 0, sizeof running);

    uint64_t i = 0;
    int c;
    while ((c = fgetc(f)) != EOF) {
        if (isspace((unsigned char)c) || c == '>') continue;
        int sym = base64_val(c);
        if (sym < 0) continue;

        if ((i & 31) == 0) {
            uint64_t blk = i >> 5;
            if (blk < num_blocks)
                for (int k = 0; k < ALPHABET_SIZE; k++)
                    cp_occ[blk].cp_count[k] = (uint32_t)running[k];
        }
        if (sym < ALPHABET_SIZE) running[sym]++;
        i++;
    }
    fclose(f);

    for (uint64_t blk = (i + 31) / 32; blk < num_blocks; blk++)
        for (int k = 0; k < ALPHABET_SIZE; k++)
            cp_occ[blk].cp_count[k] = (uint32_t)running[k];

    for (int k = 0; k < ALPHABET_SIZE; k++) {
        if (running[k] > 0xFFFFFFFFULL) {
            fprintf(stderr,
                "[FATAL] symbol %d occurs %llu times, beyond the 32-bit cp_count field\n",
                k, (unsigned long long)running[k]);
            exit(EXIT_FAILURE);
        }
    }
}

static void build_one_hot_from_bwt(
    const char *bwt_path,
    cp_occ32_t *cp_occ,
    uint64_t num_blocks)
{
    FILE *f = fopen(bwt_path, "r");
    if (!f) {
        perror(bwt_path);
        exit(EXIT_FAILURE);
    }

    uint64_t i = 0;
    int c;

    while ((c = fgetc(f)) != EOF) {
        if (isspace((unsigned char)c) || c == '>') continue;

        int sym = base64_val(c);

        if (sym < 0) {
            fprintf(stderr, "Warning: invalid BWT symbol '%c' ignored\n", c);
            continue;
        }

        uint64_t blk = i >> 5;
        uint32_t off = (uint32_t)(i & 31);

        if (blk >= num_blocks) {
            fprintf(stderr,
                "[ERROR] BWT position overflow: blk=%llu num_blocks=%llu i=%llu\n",
                (unsigned long long)blk,
                (unsigned long long)num_blocks,
                (unsigned long long)i);
            exit(EXIT_FAILURE);
        }

        if (sym >= 0 && sym < ALPHABET_SIZE) {
            cp_occ[blk].one_hot[sym] |= (uint32_t)(1u << (31 - off));
        }

        ++i;
    }

    fclose(f);
}

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr,
            "Usage: %s <bwt_file> <cp_occ_full_3step.bin>\n",
            argv[0]);
        return EXIT_FAILURE;
    }

    const char *bwt_path = argv[1];
    const char *out_path = argv[2];

    int64_t sentinel_index = -1;
    uint64_t bwt_len_non_dollar =
        count_bwt_symbols(bwt_path, &sentinel_index);

    uint64_t bwt_len_total = bwt_len_non_dollar + 1;
    uint64_t num_blocks = bwt_len_total / OCC_INTERVAL + 1;

    fprintf(stderr, "BWT non-$ length : %llu\n",
            (unsigned long long)bwt_len_non_dollar);
    fprintf(stderr, "BWT total length : %llu\n",
            (unsigned long long)bwt_len_total);
    fprintf(stderr, "Sentinel index   : %lld\n",
            (long long)sentinel_index);
    fprintf(stderr, "OCC blocks       : %llu\n",
            (unsigned long long)num_blocks);
    fprintf(stderr, "cp_occ block size: %zu bytes\n", sizeof(cp_occ32_t));

    cp_occ32_t *cp_occ =
        (cp_occ32_t *)aligned_alloc(64, num_blocks * sizeof(cp_occ32_t));

    if (!cp_occ) {
        fprintf(stderr, "[ERROR] failed to allocate cp_occ array\n");
        return EXIT_FAILURE;
    }

    memset(cp_occ, 0, num_blocks * sizeof(cp_occ32_t));

    build_cp_count_from_bwt(bwt_path, cp_occ, num_blocks);
    build_one_hot_from_bwt(bwt_path, cp_occ, num_blocks);

    rs3_occ_full_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));

    hdr.magic = RS3_OCC_MAGIC;
    hdr.version = RS3_OCC_VERSION;
    hdr.occ_interval = OCC_INTERVAL;
    hdr.alphabet_size = ALPHABET_SIZE;
    hdr.bwt_len_non_dollar = bwt_len_non_dollar;
    hdr.bwt_len_total_with_dollar = bwt_len_total;
    hdr.num_blocks = num_blocks;
    hdr.sentinel_index = sentinel_index;

    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror(out_path);
        free(cp_occ);
        return EXIT_FAILURE;
    }

    if (fwrite(&hdr, sizeof(hdr), 1, out) != 1) {
        fprintf(stderr, "[ERROR] failed to write header\n");
        fclose(out);
        free(cp_occ);
        return EXIT_FAILURE;
    }

    if (fwrite(cp_occ, sizeof(cp_occ32_t), num_blocks, out) != num_blocks) {
        fprintf(stderr, "[ERROR] failed to write cp_occ array\n");
        fclose(out);
        free(cp_occ);
        return EXIT_FAILURE;
    }

    fclose(out);
    free(cp_occ);

    fprintf(stderr, "Wrote full 3-step OCC binary: %s\n", out_path);
    return EXIT_SUCCESS;
}
