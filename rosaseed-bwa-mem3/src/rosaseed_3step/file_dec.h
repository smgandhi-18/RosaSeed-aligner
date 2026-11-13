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

#ifndef FILE_DECLARATIONS_H
#define FILE_DECLARATIONS_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <x86intrin.h>
#include <unistd.h>

extern const char *REFERENCE_GENOME_FILE;
extern const char *C_VEC_FILE;
extern const char *JUMP_TABLE_FILE;
extern const char *READS_FILE;
extern int         NUM_OF_READS_IN_FILE;

extern const char *SA_LS_WORD_BIN_FILE;
extern const char *SA_MSB_BIT_BIN_FILE;
extern const char *OCC_BIN_FILE;

extern uint64_t BWT_SIZE_REFERENCE_SIZE;
extern uint64_t rosaseed_L;
#define REF64_REFERENCE_SIZE (BWT_SIZE_REFERENCE_SIZE - 1ULL)

#define JUMP_TABLE_ENTRIES 1073741824
extern uint64_t *jump_pointers;

 extern FILE *reads_file_fp;
 extern FILE *bwt_to_ref_fp;
 extern FILE *jump_table_fp;
 extern FILE *ref_file_fp;
 extern FILE *org_bwt_to_ref_fp;
 extern FILE *c_vec_fp;
 extern FILE *bwt_fp;
 extern FILE *pivot_log_fp;
 extern FILE *read_output_fp;

#define RS3_OCC_MAGIC   0x5253334F43434655ULL
#define RS3_OCC_VERSION 1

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

extern uint64_t *c_vec;
extern uint64_t *dummy;
extern uint64_t **occ_mat;
extern uint32_t *sa_ls_word;
extern uint8_t  *sa_ms_byte;

typedef uint8_t base64_t;

void allocate_memory();
void free_memory();
void print_mem_usage(uint64_t num_blocks);

#define ALPHABET_SIZE 64
#define OCC_INTERVAL   32

typedef struct __attribute__((aligned(64))) {
    uint32_t cp_count[ALPHABET_SIZE];
    uint32_t one_hot[ALPHABET_SIZE];
} cp_occ32_t;

extern cp_occ32_t *cp_occ;

#define RS3_PREFETCH_OCC(l, h, pat, i) do {                                   \
    int _pi = (i);                                                            \
    const uint8_t *_pp = (const uint8_t *)(pat);                              \
    if (_pi >= 2 && _pp[_pi] < 4 && _pp[_pi - 1] < 4 && _pp[_pi - 2] < 4) {   \
        unsigned _ps = ((unsigned)_pp[_pi - 2] << 4) |                        \
                       ((unsigned)_pp[_pi - 1] << 2) | (unsigned)_pp[_pi];    \
        __builtin_prefetch(&cp_occ[(l) >> 5].cp_count[_ps], 0, 1);            \
        __builtin_prefetch(&cp_occ[(l) >> 5].one_hot[_ps],  0, 1);            \
        __builtin_prefetch(&cp_occ[(h) >> 5].cp_count[_ps], 0, 1);            \
        __builtin_prefetch(&cp_occ[(h) >> 5].one_hot[_ps],  0, 1);            \
    }                                                                         \
} while (0)
extern uint32_t   *mask32;

#if defined(__clang__) || defined(__GNUC__)
  #define POPCOUNT32 __builtin_popcount
#else
  #include <immintrin.h>
  static inline int POPCOUNT32(uint32_t x){ return _mm_popcnt_u32(x); }
#endif

static inline int symbol_index64(int ch) {
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'A' && ch <= 'Z') return 10 + (ch - 'A');
    if (ch >= 'a' && ch <= 'z') return 36 + (ch - 'a');
    if (ch == '{') return 62;
    if (ch == '}') return 63;
    return -1;
}

static inline char index_to_symbol64(int idx) {
    if ((unsigned)idx < 10)  return (char)('0' + idx);
    if ((unsigned)idx < 36)  return (char)('A' + (idx - 10));
    if ((unsigned)idx < 62)  return (char)('a' + (idx - 36));
    if (idx == 62) return '{';
    if (idx == 63) return '}';
    return '?';
}

static inline void build_masks32(void) {
    for (int i = 0; i <= 32; ++i) {
        mask32[i] = (i == 0) ? 0u : (~0u << (32 - i));
    }
}

#define GET_OCC32(pos, sym, out) do {                             \
    uint64_t _blk = (pos) >> 5;                          \
    uint32_t _off = (pos) & 31;                          \
    uint32_t _acc = cp_occ[_blk].cp_count[(sym)];                 \
    uint32_t _bits= cp_occ[_blk].one_hot[(sym)] & mask32[_off];   \
    (out) = (uint64_t)_acc + (uint64_t)POPCOUNT32(_bits);         \
} while(0)

typedef long int heap_data_t;

extern uint64_t number_of_zero_mutation_mappings_found;
extern uint64_t number_of_unique_zero_mutation_mappings_found;
extern uint64_t number_of_unique_mappings_after_first_jump;
extern uint64_t counter_for_heap_access;

extern uint64_t low_entropy_seed_skipped;

extern uint8_t *ref_64;
#define REF_AT(pos) (ref_64[(uint64_t)(pos)])

extern int g_min_seed_len_A;
extern int g_min_seed_len_BC;
extern int g_min_intv;
extern int g_phase1_cap;
extern int g_gap_threshold;
extern int g_num_pivots_B;
extern int g_gap_left_step;
extern int g_sa_max_occ;
extern int g_is_fastq;

#endif