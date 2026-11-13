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
#include <inttypes.h>

#define EXPECTED_REF64_LEN 0ULL

static int symbol_index64(int c)
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'Z') return 10 + (c - 'A');
    if (c >= 'a' && c <= 'z') return 36 + (c - 'a');
    if (c == '{') return 62;
    if (c == '}') return 63;
    return -1;
}

int main(int argc, char **argv)
{
    if (argc < 3 || argc > 4) {
        fprintf(stderr,
            "Usage:\n"
            "  %s <ref64_ascii_or_fasta> <ref64_gaplessgenome.bin>\n\n"
            "Example:\n"
            "  %s GaplessGenomeT2T_3step_ref.fasta ref64_gaplessgenome.bin\n",
            argv[0], argv[0]);
        return EXIT_FAILURE;
    }

    const char *in_path  = argv[1];
    const char *out_path = argv[2];
    uint64_t expected_len = (argc >= 4) ? strtoull(argv[3], NULL, 10) : EXPECTED_REF64_LEN;

    FILE *fin = fopen(in_path, "r");
    if (!fin) {
        perror(in_path);
        return EXIT_FAILURE;
    }

    FILE *fout = fopen(out_path, "wb");
    if (!fout) {
        perror(out_path);
        fclose(fin);
        return EXIT_FAILURE;
    }

    uint64_t written = 0;
    uint64_t skipped_dollars = 0;
    uint64_t skipped_ws = 0;
    uint64_t skipped_headers = 0;
    uint64_t invalid = 0;

    int c;

    while ((c = fgetc(fin)) != EOF) {
        if (isspace((unsigned char)c)) {
            skipped_ws++;
            continue;
        }

        if (c == '>') {
            skipped_headers++;
            while ((c = fgetc(fin)) != EOF && c != '\n') {
                ;
            }
            continue;
        }

        if (c == '$') {
            skipped_dollars++;
            continue;
        }

        int sym = symbol_index64(c);

        if (sym < 0) {
            fprintf(stderr,
                "Warning: invalid ref symbol '%c' ignored\n",
                (c >= 32 && c <= 126) ? c : '?');
            invalid++;
            continue;
        }

        uint8_t b = (uint8_t)sym;

        if (fwrite(&b, sizeof(uint8_t), 1, fout) != 1) {
            fprintf(stderr, "ERROR: failed writing output at symbol %" PRIu64 "\n",
                    written);
            fclose(fin);
            fclose(fout);
            return EXIT_FAILURE;
        }

        written++;
    }

    fclose(fin);
    fclose(fout);

    fprintf(stderr, "Reference64 ASCII → binary conversion complete\n");
    fprintf(stderr, "  Input              : %s\n", in_path);
    fprintf(stderr, "  Output             : %s\n", out_path);
    fprintf(stderr, "  Symbols written    : %" PRIu64 "\n", written);
    if (expected_len)
        fprintf(stderr, "  Expected symbols   : %" PRIu64 "\n", expected_len);
    fprintf(stderr, "  Dollars skipped    : %" PRIu64 "\n", skipped_dollars);
    fprintf(stderr, "  Whitespace skipped : %" PRIu64 "\n", skipped_ws);
    fprintf(stderr, "  Headers skipped    : %" PRIu64 "\n", skipped_headers);
    fprintf(stderr, "  Invalid skipped    : %" PRIu64 "\n", invalid);

    if (expected_len && written != expected_len) {
        fprintf(stderr,
            "ERROR: output length mismatch. Expected %" PRIu64 ", got %" PRIu64 "\n",
            expected_len,
            written);
        return EXIT_FAILURE;
    }

    if (invalid != 0) {
        fprintf(stderr,
            "ERROR: invalid symbols were found. Please inspect input reference.\n");
        return EXIT_FAILURE;
    }

    fprintf(stderr, "PASS: ref64 binary is valid.\n");
    return EXIT_SUCCESS;
}
