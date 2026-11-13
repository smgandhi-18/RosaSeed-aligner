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

#ifndef ROSASEED_INPROCESS_H
#define ROSASEED_INPROCESS_H

#include <stdint.h>
#include "bwamem.h"

typedef struct rosaseed_hit_s {
    int32_t rid;
    int32_t qbeg;
    int32_t len;
    int64_t rbeg;
    int32_t occ;
} rosaseed_hit_t;

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    const char *index_dir;

    int read_len;

    int min_seed_len_A;
    int min_seed_len_BC;

    int64_t min_intv;
    int phase1_cap;
    int gap_threshold;

    int num_pivots_B;
    int gap_left_step;

    uint32_t sa_max_occ;
} rosaseed_inprocess_config_t;

int rosaseed_inprocess_init(const rosaseed_inprocess_config_t *cfg);

int64_t rosaseed_inprocess_seed_batch(
    const bseq1_t *seqs,
    int64_t nseq,
    int64_t rid_start,
    rosaseed_hit_t *hitArray,
    int64_t max_hits
);

int rosaseed_inprocess_rep_bases(int64_t i);

void rosaseed_inprocess_destroy(void);

#ifdef __cplusplus
}
#endif

#endif