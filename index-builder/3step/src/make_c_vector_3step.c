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
#include <inttypes.h>

#define ALPHABET_SIZE 64

static const char ALPHA[ALPHABET_SIZE + 1] =
    "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz{}";

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr,
            "\nUsage: %s <bwt_file> <c_vector.txt>\n\n"
            "  bwt_file      the trimmed BWT from gsufsort, one byte per symbol\n"
            "  c_vector.txt  %d tab-separated prefix sums\n\n",
            argv[0], ALPHABET_SIZE);
        return EXIT_FAILURE;
    }

    uint64_t byte_count[256];
    memset(byte_count, 0, sizeof byte_count);

    FILE *f = fopen(argv[1], "rb");
    if (!f) { perror(argv[1]); return EXIT_FAILURE; }

    unsigned char *buf = (unsigned char *)malloc(1u << 24);
    if (!buf) { perror("malloc"); return EXIT_FAILURE; }
    size_t got, total = 0;
    while ((got = fread(buf, 1, 1u << 24, f)) > 0) {
        for (size_t i = 0; i < got; i++) byte_count[buf[i]]++;
        total += got;
    }
    free(buf);
    fclose(f);

    uint64_t below = 0;
    for (int b = 0; b < (unsigned char)ALPHA[0]; b++) below += byte_count[b];

    uint64_t outside = total;
    for (int i = 0; i < ALPHABET_SIZE; i++)
        outside -= byte_count[(unsigned char)ALPHA[i]];

    if (outside != below) {
        fprintf(stderr,
            "[WARN] %" PRIu64 " of %" PRIu64 " BWT bytes are outside the 64-symbol\n"
            "       alphabet, but only %" PRIu64 " of them sort before it. A symbol\n"
            "       sorting after the alphabet would make C[] wrong.\n",
            outside, total, below);
    }

    FILE *o = fopen(argv[2], "w");
    if (!o) { perror(argv[2]); return EXIT_FAILURE; }

    uint64_t running = below;
    for (int i = 0; i < ALPHABET_SIZE; i++) {
        fprintf(o, "%" PRIu64 "%c", running, (i == ALPHABET_SIZE - 1) ? '\n' : '\t');
        running += byte_count[(unsigned char)ALPHA[i]];
    }
    if (fclose(o) != 0) { perror("fclose"); return EXIT_FAILURE; }

    fprintf(stderr, "[INFO] BWT length      : %" PRIu64 "\n", total);
    fprintf(stderr, "[INFO] outside alphabet: %" PRIu64 " (sentinel)\n", outside);
    fprintf(stderr, "[INFO] C[0]            : %" PRIu64 "\n", below);
    fprintf(stderr, "[INFO] C[63] + count   : %" PRIu64 "  (should equal the BWT length)\n", running);
    if (running != total) {
        fprintf(stderr, "[FATAL] prefix sums end at %" PRIu64 ", expected %" PRIu64 "\n",
                running, total);
        return EXIT_FAILURE;
    }
    fprintf(stderr, "[INFO] wrote %s\n", argv[2]);
    return EXIT_SUCCESS;
}
