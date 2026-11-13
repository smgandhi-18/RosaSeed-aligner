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

#define READ_BUF_ENTRIES  (1 << 22)
#define WRITE_BUF_ENTRIES (1 << 20)
#define REPORT_EVERY      100000000ULL

static uint64_t file_size_bytes(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); exit(EXIT_FAILURE); }
    if (fseeko(f, 0, SEEK_END) != 0) { perror("fseeko"); exit(EXIT_FAILURE); }
    off_t sz = ftello(f);
    fclose(f);
    return (uint64_t)sz;
}

static void convert_one_cf(const char *sa_path,
                            const char *out_dir,
                            uint64_t    sa_n,
                            int         cf)
{
    if (cf != 1 && cf != 2 && cf != 4 && cf != 8) {
        fprintf(stderr, "Invalid CF=%d (must be 1,2,4,8)\n", cf);
        exit(EXIT_FAILURE);
    }

    int      power       = __builtin_ctz((unsigned)cf);
    uint64_t sample_mask = (uint64_t)cf - 1;
    uint64_t sa_sampled  = (sa_n + sample_mask) >> power;

    char path_ls[1024], path_ms[1024];
    snprintf(path_ls, sizeof(path_ls), "%s/sa_ls_word_cf%d.bin", out_dir, cf);
    snprintf(path_ms, sizeof(path_ms), "%s/sa_ms_byte_cf%d.bin", out_dir, cf);

    FILE *fin = fopen(sa_path, "rb");
    FILE *f32 = fopen(path_ls, "wb");
    FILE *f8  = fopen(path_ms, "wb");

    if (!fin) { perror(sa_path); exit(EXIT_FAILURE); }
    if (!f32) { perror(path_ls); exit(EXIT_FAILURE); }
    if (!f8)  { perror(path_ms); exit(EXIT_FAILURE); }

    uint64_t *rbuf  = (uint64_t *)malloc(READ_BUF_ENTRIES  * sizeof(uint64_t));
    uint32_t *wls   = (uint32_t *)malloc(WRITE_BUF_ENTRIES * sizeof(uint32_t));
    uint8_t  *wms   = (uint8_t  *)malloc(WRITE_BUF_ENTRIES * sizeof(uint8_t));

    if (!rbuf || !wls || !wms) { perror("malloc"); exit(EXIT_FAILURE); }

    uint64_t row           = 0;
    uint64_t total_written = 0;
    uint64_t w_buf         = 0;
    uint64_t sentinel_row  = UINT64_MAX;

    clock_t t0 = clock();

    fprintf(stderr, "[CF=%d] sa_n=%llu  sampled=%llu  paths:\n"
                    "        LS: %s\n"
                    "        MS: %s\n",
            cf, (unsigned long long)sa_n,
            (unsigned long long)sa_sampled, path_ls, path_ms);

    size_t nread;
    while ((nread = fread(rbuf, sizeof(uint64_t),
                          READ_BUF_ENTRIES, fin)) > 0) {

        for (size_t i = 0; i < nread; i++, row++) {

            uint64_t x = rbuf[i];

            if (x == 0) sentinel_row = row;

            if ((row & sample_mask) == 0) {
                wls[w_buf] = (uint32_t)( x         & 0xFFFFFFFFULL);
                wms[w_buf] = (uint8_t) ((x >> 32)  & 0xFFULL);
                w_buf++;

                if (w_buf == WRITE_BUF_ENTRIES) {
                    if (fwrite(wls, sizeof(uint32_t), w_buf, f32) != w_buf ||
                        fwrite(wms, sizeof(uint8_t),  w_buf, f8)  != w_buf) {
                        fprintf(stderr, "Write error CF=%d\n", cf);
                        exit(EXIT_FAILURE);
                    }
                    total_written += w_buf;
                    w_buf = 0;

                    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
                    fprintf(stderr, "\r[CF=%d]  %6.2f%%  (%llu / %llu sampled)  %.0fs",
                            cf,
                            100.0 * (double)total_written / (double)sa_sampled,
                            (unsigned long long)total_written,
                            (unsigned long long)sa_sampled,
                            el);
                }
            }
        }

        if (row % REPORT_EVERY == 0) {
            double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
            fprintf(stderr, "\r[CF=%d]  row %llu / %llu  %.0fs   ",
                    cf, (unsigned long long)row,
                    (unsigned long long)sa_n, el);
        }
    }

    if (w_buf > 0) {
        if (fwrite(wls, sizeof(uint32_t), w_buf, f32) != w_buf ||
            fwrite(wms, sizeof(uint8_t),  w_buf, f8)  != w_buf) {
            fprintf(stderr, "Final write error CF=%d\n", cf);
            exit(EXIT_FAILURE);
        }
        total_written += w_buf;
    }

    double elapsed = (double)(clock()-t0)/CLOCKS_PER_SEC;

    fclose(fin); fclose(f32); fclose(f8);
    free(rbuf);  free(wls);   free(wms);

    fprintf(stderr,
            "\r[CF=%d]  done in %.1fs\n"
            "  SA rows read             : %llu\n"
            "  sampled entries expected : %llu\n"
            "  sampled entries written  : %llu\n"
            "  sentinel (SA==0) row     : %llu\n"
            "  LS file size             : %llu bytes  (%.2f GB)\n"
            "  MS file size             : %llu bytes  (%.2f GB)\n",
            cf, elapsed,
            (unsigned long long)row,
            (unsigned long long)sa_sampled,
            (unsigned long long)total_written,
            (unsigned long long)sentinel_row,
            (unsigned long long)(total_written * 4),
            (double)(total_written * 4) / 1073741824.0 ,
            (unsigned long long)(total_written * 1),
            (double)(total_written * 1) / 1073741824.0 );

    if (total_written != sa_sampled) {
        fprintf(stderr,
                "[ERROR] CF=%d: wrote %llu but expected %llu\n",
                cf,
                (unsigned long long)total_written,
                (unsigned long long)sa_sampled);
        exit(EXIT_FAILURE);
    }
    fprintf(stderr, "  [OK] CF=%d count matches.\n\n", cf);
}

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr,
            "\nUsage: %s <sa_binary_file> <out_dir>\n\n"
            "  sa_binary_file  trimmed binary SA from gsufsort-64 (.8.sa)\n"
            "                  each entry is a little-endian int64_t\n"
            "  out_dir         directory to write CF output files into\n\n"
            "Outputs for each CF in {1,2,4,8}:\n"
            "  sa_ls_word_cfX.bin  lower 32 bits  (uint32_t per sampled entry)\n"
            "  sa_ms_byte_cfX.bin  bits 32..39    (uint8_t  per sampled entry)\n\n"
            "Kernel reconstructs: sa_val = ((uint64_t)ms << 32) | ls\n\n",
            argv[0]);
        return EXIT_FAILURE;
    }

    const char *sa_path = argv[1];
    const char *out_dir = argv[2];

    uint64_t sa_bytes = file_size_bytes(sa_path);
    if (sa_bytes % sizeof(uint64_t) != 0) {
        fprintf(stderr,
                "[ERROR] SA file size %llu is not a multiple of 8.\n"
                "        Is this the correct binary SA file?\n",
                (unsigned long long)sa_bytes);
        return EXIT_FAILURE;
    }
    uint64_t sa_n = sa_bytes / sizeof(uint64_t);

    fprintf(stderr,
            "──────────────────────────────────────────────\n"
            " convert_sa_to_bin_CF\n"
            "──────────────────────────────────────────────\n"
            " SA file  : %s\n"
            " SA size  : %llu bytes\n"
            " SA_N     : %llu entries\n"
            " Out dir  : %s\n"
            "──────────────────────────────────────────────\n\n",
            sa_path,
            (unsigned long long)sa_bytes,
            (unsigned long long)sa_n,
            out_dir);

    int cfs[] = {1, 2, 4, 8};
    for (int i = 0; i < 4; i++)
        convert_one_cf(sa_path, out_dir, sa_n, cfs[i]);

    fprintf(stderr,
            "──────────────────────────────────────────────\n"
            " All CF files generated.\n"
            "──────────────────────────────────────────────\n");
    return EXIT_SUCCESS;
}
