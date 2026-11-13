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
#ifndef PHASEA_DEC_H
#define PHASEA_DEC_H

#include <stdint.h>
#include <stddef.h>

#ifndef RS_BATCH_MAX_READ_LEN
#  define RS_BATCH_MAX_READ_LEN 251
#endif

#ifndef RS_BATCH
#  define RS_BATCH 32
#endif

typedef struct {
    uint8_t  f4 [RS_BATCH_MAX_READ_LEN];
    uint8_t  rc4[RS_BATCH_MAX_READ_LEN];

    int      chosen_strand;
    uint64_t l0;
    uint64_t h0;
    uint64_t d0;

    int      read_len;
    int      global_rid;
    int      active;
} PhaseI_SlotState;

#ifdef __cplusplus
extern "C" {
#endif

void phaseI_probe_first_pivot(PhaseI_SlotState *slot);

const uint16_t *phaseI_last_rep_bases(void);

void phaseI_batch_interleaved(
    const uint8_t **f4,
    const uint8_t **rc4,
    const int      *read_lens,
    const int      *read_ctrs,
    SMEM          **matchArrays,
    uint64_t      **nSMEMs,
    int            *chosen_strands,
    int             nreads);

#ifdef __cplusplus
}
#endif

#endif
