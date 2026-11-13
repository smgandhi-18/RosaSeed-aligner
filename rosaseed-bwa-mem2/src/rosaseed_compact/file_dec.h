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

extern const char *REFERENCE_BIN_FILE;
extern const char *C_VEC_FILE;
extern const char *BWT_FILE;
extern const char *JUMP_TABLE_FILE;
extern const char *READS_FILE;
extern int         NUM_OF_READS_IN_FILE;

extern const char *SA_LS_WORD_BIN_FILE;
extern const char *SA_MSB_BIT_BIN_FILE;
extern const char *OCC_BIN_FILE;

extern uint64_t BWT_SIZE_REFERENCE_SIZE;

#define RS_MAX_BWT_LEN   8589934592ULL   /* 2^33: SA values are 33 bits */
#define RS_MAX_GENOME_BP 4294967296ULL   /* 2^32 bp */

#ifdef LOAD_JTABLE_14nt
    #define JUMP_TABLE_ENTRIES 268435456ULL
#endif
#ifdef LOAD_JTABLE_15nt
    #define JUMP_TABLE_ENTRIES 1073741824ULL
#endif
#ifdef LOAD_JTABLE_16nt
    #define JUMP_TABLE_ENTRIES 4294967296ULL
#endif

#ifndef JUMP_TABLE_ENTRIES
    #define JUMP_TABLE_ENTRIES 268435456ULL
#endif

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

extern uint64_t *c_vec;
extern uint64_t *dummy;
extern uint64_t **occ_mat;
extern uint32_t *sa_ls_word;
extern uint8_t  *sa_ms_byte;
#define sa_msb_bit sa_ms_byte

void allocate_memory();
void free_memory();
void print_fm_memory_report(void);

#define ALPHABET_SIZE 4
#define OCC_INTERVAL  32

typedef struct {
    uint32_t cp_count[ALPHABET_SIZE];
    uint32_t one_hot[ALPHABET_SIZE];
} cp_occ32_t;

extern cp_occ32_t *cp_occ;
extern uint32_t   *mask32;

#if defined(__clang__) || defined(__GNUC__)
  #define POPCOUNT32 __builtin_popcount
#else
  #include <immintrin.h>
  static inline int POPCOUNT32(uint32_t x){ return _mm_popcnt_u32(x); }
#endif

static inline void build_masks32(void) {
    for (int i = 0; i <= 32; ++i) {
        mask32[i] = (i == 0) ? 0u : (~0u << (32 - i));
    }
}

#define GET_OCC32(pos, sym, out) do {                             \
    uint64_t _blk = (pos) >> 5;                          \
    uint32_t _off = (pos) & 31;                          \
    uint32_t _acc = cp_occ[_blk].cp_count[(sym)];                 \
    uint32_t prefix_mask = _off ? (~0u << (32 - _off)) : 0u; \
    uint32_t _bits= cp_occ[_blk].one_hot[(sym)] & prefix_mask;   \
    (out) = (uint64_t)_acc + (uint64_t)POPCOUNT32(_bits);         \
} while(0)
typedef long int heap_data_t;

#define PACK_REF4 1

#if PACK_REF4

extern uint8_t *ref4_packed;

static inline __attribute__((always_inline))
uint8_t ref4_get(const uint8_t *buf, uint64_t i)
{
    uint8_t x = buf[i >> 2];
    uint8_t shift = (uint8_t)(6 - 2 * (i & 3));
    return (uint8_t)((x >> shift) & 0x03);
}

static inline __attribute__((always_inline))
void ref4_set(uint8_t *buf, uint64_t i, uint8_t v)
{
    uint64_t b = i >> 2;
    uint8_t shift = (uint8_t)(6 - 2 * (i & 3));
    uint8_t mask = (uint8_t)(0x03u << shift);

    buf[b] = (uint8_t)((buf[b] & ~mask) | ((v & 0x03u) << shift));
}

#define REF_AT(pos) ref4_get(ref4_packed, (uint64_t)(pos))

#else

extern uint8_t *ref_4;

static inline __attribute__((always_inline))
uint8_t REF_AT(uint64_t pos)
{
    return ref_4[pos];
}

#endif

#endif