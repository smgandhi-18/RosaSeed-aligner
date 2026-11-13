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

#include "read_init.h"
#include "macros.h"
#include "file_dec.h"

extern FILE *reads_file_fp;

static inline uint8_t nt2b4(char c)
{
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default:
            fprintf(stderr, "Invalid nucleotide '%c' in read.\n", c);
            exit(EXIT_FAILURE);
    }
}

static inline uint8_t b4_rc(uint8_t b)
{
    return (b ^ 0x3);
}

static inline void skip_line(FILE *fp)
{
    int c;
    while ((c = fgetc(fp)) != '\n' && c != EOF) {
        ;
    }
}

int get_forward_RC_shortread_b4(
    uint8_t pat_f4[],
    uint8_t pat_rc4[],
    int read_len_bases)
{
    char buffer[READ_LENGTH_BASE4 + 4];

    if (g_is_fastq) {
        if (fgets(buffer, sizeof(buffer), reads_file_fp) == NULL)
            return 0;

        if (fgets(buffer, sizeof(buffer), reads_file_fp) == NULL)
            return 0;

        buffer[strcspn(buffer, "\r\n")] = '\0';

        skip_line(reads_file_fp);

        skip_line(reads_file_fp);

    } else {
        if (fscanf(reads_file_fp, "%s", buffer) != 1)
            return 0;
    }

    int L = (int)strlen(buffer);

    if (L != read_len_bases) {
        fprintf(stderr,
            "ERROR: Read length mismatch. Expected %d bases, got %d.\n",
            read_len_bases, L);
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < read_len_bases; i++) {
        pat_f4[i] = nt2b4(buffer[i]);
    }

    for (int i = 0; i < read_len_bases; i++) {
        pat_rc4[i] = b4_rc(pat_f4[read_len_bases - 1 - i]);
    }

    return 1;
}