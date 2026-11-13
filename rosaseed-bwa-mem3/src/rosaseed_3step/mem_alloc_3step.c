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
#include "file_dec.h"
#include "mm_malloc.h"
#include "macros.h"

extern void unmap_all_index_regions(void);

FILE *reads_file_fp = NULL;
FILE *bwt_to_ref_fp = NULL;
FILE *jump_table_fp = NULL;
FILE *ref_file_fp = NULL;
FILE *org_bwt_to_ref_fp = NULL;
FILE *c_vec_fp = NULL;
FILE *occ_mat_fp = NULL;
FILE *bwt_fp = NULL;
FILE *read_output_fp = NULL;
FILE *jump_masks_fp = NULL;

uint64_t *c_vec = NULL;
uint64_t *dummy = NULL;
uint64_t **occ_mat = NULL;
uint64_t *one_hot_mask_array = NULL;
cp_occ32_t *cp_occ   = NULL;
uint32_t   *mask32   = NULL;
uint64_t *jump_pointers = NULL;
uint8_t  *ref_64 = NULL;
uint32_t *sa_ls_word = NULL;
uint8_t  *sa_ms_byte = NULL;

void allocate_memory() {
    if (posix_memalign((void**)&jump_pointers, 64,
                        JUMP_TABLE_ENTRIES * sizeof(uint64_t)) != 0) {
        fprintf(stderr, "Memory alignment failed for jump_pointers\n");
        exit(EXIT_FAILURE);
    }

    const size_t sa_n = (size_t)SA_SAMPLED_SIZE;
    if (posix_memalign((void**)&sa_ls_word, 64, sa_n * sizeof(uint32_t)) != 0) {
        perror("posix_memalign sa_ls_word"); exit(EXIT_FAILURE);
    }
    if (posix_memalign((void**)&sa_ms_byte, 64, sa_n * sizeof(uint8_t)) != 0) {
        perror("posix_memalign sa_ms_byte"); exit(EXIT_FAILURE);
    }

    ref_64 = (uint8_t *)_mm_malloc(
                (size_t)BWT_SIZE_REFERENCE_SIZE * sizeof(uint8_t), 64);
    if (!ref_64) { perror("ref_64 alloc"); exit(EXIT_FAILURE); }

    dummy = (uint64_t *)malloc(4 * sizeof(uint64_t));
    if (!dummy) { perror("dummy alloc"); exit(EXIT_FAILURE); }

    if (posix_memalign((void**)&c_vec, 64,
                        (ALPHABET_SIZE + 1) * sizeof(uint64_t)) != 0) {
        fprintf(stderr, "Memory alignment failed for c_vec\n");
        exit(EXIT_FAILURE);
    }

    const uint64_t num_blocks =
        BWT_SIZE_REFERENCE_SIZE / OCC_INTERVAL + 1;
    cp_occ = (cp_occ32_t*)_mm_malloc(num_blocks * sizeof(cp_occ32_t), 64);
    if (!cp_occ) { perror("cp_occ alloc"); exit(EXIT_FAILURE); }

    mask32 = (uint32_t*)_mm_malloc(33 * sizeof(uint32_t), 64);
    if (!mask32) { perror("mask32 alloc"); exit(EXIT_FAILURE); }
    build_masks32();

    print_mem_usage(num_blocks);
}

void free_memory() {
    unmap_all_index_regions();
    sa_ls_word    = NULL;
    sa_ms_byte    = NULL;
    jump_pointers = NULL;
    ref_64        = NULL;
    cp_occ        = NULL;

    free(dummy);   dummy = NULL;
    free(c_vec);   c_vec = NULL;
    if (mask32) { _mm_free(mask32); mask32 = NULL; }
}

static inline double bytes_to_mb(uint64_t b) { return (double)b / (1024.0*1024.0); }

void print_mem_usage(uint64_t num_blocks) {
    uint64_t bytes_jump   = (uint64_t)JUMP_TABLE_ENTRIES * sizeof(uint64_t);
    uint64_t bytes_sa     = (uint64_t)SA_SAMPLED_SIZE * (sizeof(uint32_t) + sizeof(uint8_t));
    uint64_t bytes_ref64  = (uint64_t)BWT_SIZE_REFERENCE_SIZE * sizeof(uint8_t);
    uint64_t bytes_cvec   = (uint64_t)(ALPHABET_SIZE + 1) * sizeof(uint64_t);
    uint64_t bytes_cpocc  = (uint64_t)num_blocks * sizeof(cp_occ32_t);
    uint64_t bytes_mask32 = (uint64_t)33 * sizeof(uint32_t);
    uint64_t bytes_dummy  = (uint64_t)4 * sizeof(uint64_t);
    uint64_t total = bytes_jump + bytes_sa + bytes_ref64 + bytes_cvec +
                     bytes_cpocc + bytes_mask32 + bytes_dummy;

    fprintf(stderr, "\n================ Memory Usage ================\n");
    fprintf(stderr, "jump_pointers   : %12llu bytes  (%.2f MB)\n",
            (unsigned long long)bytes_jump,   bytes_to_mb(bytes_jump));
    fprintf(stderr, "sa_binary       : %12llu bytes  (%.2f MB)\n",
            (unsigned long long)bytes_sa,     bytes_to_mb(bytes_sa));
    fprintf(stderr, "ref_64          : %12llu bytes  (%.2f MB)\n",
            (unsigned long long)bytes_ref64,  bytes_to_mb(bytes_ref64));
    fprintf(stderr, "c_vec           : %12llu bytes  (%.4f MB)\n",
            (unsigned long long)bytes_cvec,   bytes_to_mb(bytes_cvec));
    fprintf(stderr, "cp_occ          : %12llu bytes  (%.2f MB)  "
            "num_blocks=%llu  sizeof(cp_occ32_t)=%zu\n",
            (unsigned long long)bytes_cpocc,  bytes_to_mb(bytes_cpocc),
            (unsigned long long)num_blocks,   sizeof(cp_occ32_t));
    fprintf(stderr, "mask32          : %12llu bytes  (%.4f MB)\n",
            (unsigned long long)bytes_mask32, bytes_to_mb(bytes_mask32));
    fprintf(stderr, "dummy           : %12llu bytes  (%.4f MB)\n",
            (unsigned long long)bytes_dummy,  bytes_to_mb(bytes_dummy));
    fprintf(stderr, "----------------------------------------------\n");
    fprintf(stderr, "TOTAL           : %12llu bytes  (%.2f MB)\n",
            (unsigned long long)total, bytes_to_mb(total));
    fprintf(stderr, "==============================================\n\n");
}
