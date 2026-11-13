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
#include <ctype.h>

#define MAX_REF_LEN 7000000000ULL
#define WRITE_BUF_SIZE (1 << 20)
#define LINE_LEN 80

static const char BASE64_SYMBOLS[] =
    "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz{}";

int nt_to_int(char nt) {
    switch (toupper(nt)) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

char rev_comp_nt(char nt) {
    switch (toupper(nt)) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}

char encode_triplet(char n1, char n2, char n3) {
    int v1 = nt_to_int(n1);
    int v2 = nt_to_int(n2);
    int v3 = nt_to_int(n3);

    if (v1 < 0 || v2 < 0 || v3 < 0) return 'N';

    int code = v1 * 16 + v2 * 4 + v3;

    return BASE64_SYMBOLS[code];
}

void generate_base4_reverse_complement(const char *ref_in, char *ref_rc) {
    size_t len = strlen(ref_in);
    for (size_t i = 0; i < len; i++) {
        char original_base = ref_in[len - 1 - i];
        ref_rc[i] = rev_comp_nt(original_base);
    }
    ref_rc[len] = '\0';
}

void build_three_offset_references(const char *ref, char *ref_0, char *ref_1, char *ref_2) {
    size_t len = strlen(ref);
    size_t idx_0 = 0, idx_1 = 0, idx_2 = 0;

    for (size_t i = 0; i + 2 < len; i += 3)
        ref_0[idx_0++] = encode_triplet(ref[i], ref[i+1], ref[i+2]);
    ref_0[idx_0] = '\0';

    for (size_t i = 1; i + 2 < len; i += 3)
        ref_1[idx_1++] = encode_triplet(ref[i], ref[i+1], ref[i+2]);
    ref_1[idx_1] = '\0';

    for (size_t i = 2; i + 2 < len; i += 3)
        ref_2[idx_2++] = encode_triplet(ref[i], ref[i+1], ref[i+2]);
    ref_2[idx_2] = '\0';
}

void print_segment_info(const char *name, const char *seq) {
    size_t len = strlen(seq);
    size_t print_len = (len < 5) ? len : 5;

    printf("\n--- %s ---\n", name);
    printf("Length: %zu symbols (Base-64)\n", len);

    printf("Start: ");
    for (size_t i = 0; i < print_len; i++) {
        putchar(seq[i]);
    }
    printf("\n");

    if (len > 5) {
        printf("End:   ");
        for (size_t i = len - 5; i < len; i++) {
            putchar(seq[i]);
        }
        printf("\n");
    } else if (len > 0) {
        printf("End:   (Sequence too short to show distinct last 5)\n");
    } else {
        printf("End:   (Empty sequence)\n");
    }
}

char* read_fasta(const char *filename) {
    FILE *fp = fopen(filename, "r");
    if (!fp) {
        perror("Error opening FASTA file");
        exit(1);
    }

    char *seq = malloc(MAX_REF_LEN);
    if (!seq) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(1);
    }

    size_t len = 0;
    char line[1024];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '>') continue;
        for (int i = 0; line[i]; i++) {
            char c = line[i];
            if (!isspace(c) && strchr("ACGTacgt", c))
                seq[len++] = toupper(c);
        }
        if (len >= MAX_REF_LEN - 1) {
            fprintf(stderr, "Reference exceeds MAX_REF_LEN limit.\n");
            exit(1);
        }
    }
    seq[len] = '\0';
    fclose(fp);
    return seq;
}

void write_fasta(const char *filename, const char *header, const char *seq) {
    FILE *fp = fopen(filename, "w");
    if (!fp) {
        perror("Error writing FASTA file");
        exit(1);
    }

    fprintf(fp, ">%s\n", header);
    size_t seq_len = strlen(seq);
    size_t count = 0;
    char *buf = malloc(WRITE_BUF_SIZE);
    if (!buf) {
        fprintf(stderr, "Buffer allocation failed\n");
        exit(1);
    }

    for (size_t i = 0; i < seq_len; i++) {
        buf[count++] = seq[i];
        if ((i + 1) % LINE_LEN == 0) buf[count++] = '\n';
        if (count >= WRITE_BUF_SIZE - LINE_LEN) {
            fwrite(buf, 1, count, fp);
            count = 0;
        }
    }

    if (count > 0) {
        fwrite(buf, 1, count, fp);
        if (seq_len % LINE_LEN != 0) fputc('\n', fp);
    }

    free(buf);
    fclose(fp);
}

int main(int argc, char *argv[]) {
    if (argc != 3) {
        fprintf(stderr,
            "\nUsage: %s <clean_reference.txt> <out_text>\n\n"
            "  clean_reference.txt  output of preprocess_genome: one line of ACGT\n"
            "  out_text             the derived text, written flat with no header\n"
            "                       and no line breaks, exactly 6 * floor(L/3) bytes\n\n"
            "Builds the six phase-texts F0 F1 F2 RC0 RC1 RC2 in the 64-symbol\n"
            "alphabet, three nucleotides per symbol. A trailing L mod 3 remainder\n"
            "is truncated, not padded.\n\n", argv[0]);
        return 1;
    }

    char *ref = read_fasta(argv[1]);
    size_t ref_len = strlen(ref);
    printf("Reference length: %zu bases (Base-4)\n", ref_len);

    size_t encoded_len = ref_len / 3 + 3;
    size_t rc_base4_len = ref_len + 1;

    char *ref_rc_base4 = malloc(rc_base4_len);

    char *ref_0 = malloc(encoded_len);
    char *ref_1 = malloc(encoded_len);
    char *ref_2 = malloc(encoded_len);

    char *rc_0  = malloc(encoded_len);
    char *rc_1  = malloc(encoded_len);
    char *rc_2  = malloc(encoded_len);

    if (!ref_rc_base4 || !ref_0 || !ref_1 || !ref_2 || !rc_0 || !rc_1 || !rc_2) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(1);
    }

    build_three_offset_references(ref, ref_0, ref_1, ref_2);

    generate_base4_reverse_complement(ref, ref_rc_base4);

    build_three_offset_references(ref_rc_base4, rc_0, rc_1, rc_2);

    printf("\n\n=============== Three-Step Reference Segment Details ==============\n");
    print_segment_info("Forward 0 (F0)", ref_0);
    print_segment_info("Forward 1 (F1)", ref_1);
    print_segment_info("Forward 2 (F2)", ref_2);
    print_segment_info("RC 0 (RC0) - Mapped from Base-4 RC", rc_0);
    print_segment_info("RC 1 (RC1) - Mapped from Base-4 RC", rc_1);
    print_segment_info("RC 2 (RC2) - Mapped from Base-4 RC", rc_2);
    printf("=================================================================\n");

    size_t len_0 = strlen(ref_0);
    size_t len_1 = strlen(ref_1);
    size_t len_2 = strlen(ref_2);
    size_t len_rc_0 = strlen(rc_0);
    size_t len_rc_1 = strlen(rc_1);
    size_t len_rc_2 = strlen(rc_2);

    size_t total_len = len_0 + len_1 + len_2 + len_rc_0 + len_rc_1 + len_rc_2;
    printf("Total encoded Base-64 reference length: %zu symbols\n", total_len);

    char *final_ref = malloc(total_len + 1);
    if (!final_ref) {
        fprintf(stderr, "Final memory allocation failed\n");
        exit(1);
    }

    char *dst = final_ref;
    memcpy(dst, ref_0, len_0); dst += len_0;
    memcpy(dst, ref_1, len_1); dst += len_1;
    memcpy(dst, ref_2, len_2); dst += len_2;

    memcpy(dst, rc_0, len_rc_0); dst += len_rc_0;
    memcpy(dst, rc_1, len_rc_1); dst += len_rc_1;
    memcpy(dst, rc_2, len_rc_2); dst += len_rc_2;

    *dst = '\0';

    {
        FILE *fo = fopen(argv[2], "wb");
        if (!fo) { perror("Error writing derived text"); exit(1); }
        if (fwrite(final_ref, 1, total_len, fo) != total_len) {
            fprintf(stderr, "Error: short write to %s\n", argv[2]);
            exit(1);
        }
        if (fclose(fo) != 0) { perror("Error closing derived text"); exit(1); }
    }
    printf("Wrote the derived three-step text to %s (%zu symbols)\n", argv[2], total_len);

    free(ref); free(ref_rc_base4);
    free(ref_0); free(ref_1); free(ref_2);
    free(rc_0); free(rc_1); free(rc_2);
    free(final_ref);
    return 0;
}