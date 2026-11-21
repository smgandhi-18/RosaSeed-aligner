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
#ifndef _MACROS_H
#define _MACROS_H

#include <stdint.h>
#include <stdbool.h>

/* "not computed yet" marker for a reference position; 0 is a valid position */
#define RS_POS_UNSET (UINT64_MAX - 1)

#define MATCH_ARRAY_CAPACITY  512

#include <stdio.h>
#include <stdint.h>

#define RS_SMEM_FULL(n)  ((int64_t)(n) >= (int64_t)MATCH_ARRAY_CAPACITY)

#define RS_SMEM_WARN_ONCE(phase)                                              \
    do {                                                                      \
        static __thread int _rs_warned = 0;                                   \
        if (!_rs_warned) {                                                    \
            _rs_warned = 1;                                                   \
            fprintf(stderr,                                                   \
                "[RosaSeed-3step] %s: per-read SMEM buffer full (%d); dropping "\
                "surplus seeds for this read. Raise MATCH_ARRAY_CAPACITY if "  \
                "this is frequent.\n", (phase), MATCH_ARRAY_CAPACITY);        \
        }                                                                     \
    } while (0)

#ifndef DEFAULT_MIN_SEED_LEN_A
#define DEFAULT_MIN_SEED_LEN_A 19
#endif

#ifndef DEFAULT_MIN_SEED_LEN_BC
#define DEFAULT_MIN_SEED_LEN_BC 19
#endif

#ifndef DEFAULT_MIN_INTV
#define DEFAULT_MIN_INTV 20
#endif

#ifndef DEFAULT_PHASE1_CAP
#define DEFAULT_PHASE1_CAP 5000
#endif

#ifndef DEFAULT_GAP_THRESHOLD
#define DEFAULT_GAP_THRESHOLD 5
#endif

#ifndef DEFAULT_NUM_PIVOTS_B
#define DEFAULT_NUM_PIVOTS_B 3
#endif

#ifndef DEFAULT_GAP_LEFT_STEP
#define DEFAULT_GAP_LEFT_STEP 4
#endif

#ifndef DEFAULT_SA_MAX_OCC
#define DEFAULT_SA_MAX_OCC 500
#endif

static const int LINE_LENGTH_FASTQ = 1000;
static const int READ_LENGTH_FASTQ = 4;
static const int MINIMUM_SEEDLENGTH = 19;
static const int SPLIT_WIDTH = 10;
static const float SPLIT_FACTOR = 1.5;
static const int64_t min_inv_threshold = 20;
static const int READ_LENGTH_BASE4 = 150;
static const uint32_t MAX_SEEDS_PER_READ = 5000;

#ifdef DEBUG_MODE
#define DEBUG_PRINTF(fmt, ...) printf(fmt, ##__VA_ARGS__)
#else
#define DEBUG_PRINTF(fmt, ...) \
    do                         \
    {                          \
    } while (0)
#endif

#ifdef DEBUG_MODE_P2
#define DEBUG_PRINTF_P2(fmt, ...) printf(fmt, ##__VA_ARGS__)
#else
#define DEBUG_PRINTF_P2(fmt, ...) \
    do                            \
    {                             \
    } while (0)
#endif

#define NOT_FOUND 0
#define FOUND 1

typedef struct smem_struct
{
    uint64_t low_ptr_read;
    uint64_t low_ptr_rc_read;
    uint64_t unique_ref_pointer;

    int start_idx;
    int end_idx;
    int smem_score;
    int rid;

    bool unique_flag;
    uint8_t seed_strand;

    uint64_t unique_leftmost_symbol_pos;
    uint8_t  unique_leftmost_base_off;
} SMEM;

#define MIDPOINT_SEEDING_ROUND

#define MAX_PROF_ENTRIES 256
#define MAX_PATTERN_SIZE 250

#ifndef JT_LEN_NT_3STEP
#define JT_LEN_NT_3STEP  15
#endif

#define BASES_PER_SYM    3

#define KMER_BASES    JT_LEN_NT_3STEP

static const int PATTERN_FIXED_LENGTH = (READ_LENGTH_BASE4 / BASES_PER_SYM);

#ifndef SA_COMPRESSION_FACTOR_POWER
#define SA_COMPRESSION_FACTOR_POWER 0
#endif

#define SA_INDEX_AND_SAMPLE ((1u << SA_COMPRESSION_FACTOR_POWER) - 1)

#define SA_SAMPLED_SIZE \
    ((BWT_SIZE_REFERENCE_SIZE + SA_INDEX_AND_SAMPLE) >> SA_COMPRESSION_FACTOR_POWER)

#endif
