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

#ifndef GAP_FILL_PHASE_H
#define GAP_FILL_PHASE_H

#include <stdint.h>
#include "macros.h"
#include "file_dec.h"
#include "bwa.h"
#include "helper_functions.h"

#define GAP_THRESHOLD       5
#define GAP_LEFT_STEP       4

#define MAX_PIVOTS_PER_GAP  ((READ_LEN / GAP_LEFT_STEP) + 4)
#define MAX_ADAPTIVE_PIVOTS 64

extern int g_gap_threshold;
extern int g_gap_left_step;

void     fm_index_mapping_backward_search(uint64_t *low, uint64_t *high,
                                          base16_t nuc_in_read);
uint64_t reconstruct_ref_base_index(uint64_t sa_rank_low);
void     extract_jump_bounds(uint64_t jump_entry,
                             uint64_t *l, uint64_t *h, uint64_t *diff);

void gap_fill_phase(
    const uint8_t  *pat_f4,
    const uint8_t  *pat_rc4,
    SMEM           *matchArray,
    uint64_t       *total_smem,
    uint64_t        matchArray_capacity,
    int             rid,
    int64_t         min_intv,
    int             chosen_strand,
    int             read_len);

#endif
