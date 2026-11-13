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

#include "seeding_kernel.h"
#include "file_dec.h"
#include "load_data.h"
#include "macros.h"
#include "profiling.h"
#include "read_init.h"
#include "helper_functions.h"

void init_three_step_mapinfo(ThreeStepMapInfo *info, uint64_t L)
{
    info->L = L;

    info->n0 = L / 3;
    info->n1 = (L >= 1) ? ((L - 1) / 3) : 0;
    info->n2 = (L >= 2) ? ((L - 2) / 3) : 0;

    info->off_f0  = 0;
    info->off_f1  = info->off_f0 + info->n0;
    info->off_f2  = info->off_f1 + info->n1;

    info->off_rc0 = info->off_f2 + info->n2;
    info->off_rc1 = info->off_rc0 + info->n0;
    info->off_rc2 = info->off_rc1 + info->n1;

    info->total_derived = info->off_rc2 + info->n2;
}

static inline uint64_t translate_3step_symbol_to_base4_raw(
    const ThreeStepMapInfo *info,
    uint64_t p)
{
    uint64_t local;

    if (p < info->off_f1) {
        local = p - info->off_f0;
        return 3ULL * local + 0;
    }

    if (p < info->off_f2) {
        local = p - info->off_f1;
        return 3ULL * local + 1;
    }

    if (p < info->off_rc0) {
        local = p - info->off_f2;
        return 3ULL * local + 2;
    }

    if (p < info->off_rc1) {
        local = p - info->off_rc0;
        return info->L + 3ULL * local + 0;
    }

    if (p < info->off_rc2) {
        local = p - info->off_rc1;
        return info->L + 3ULL * local + 1;
    }

    if (p < info->total_derived) {
        local = p - info->off_rc2;
        return info->L + 3ULL * local + 2;
    }

    return UINT64_MAX;
}

int rosaseed_compare_smem(const void *a, const void *b)
{
    SMEM *pa = (SMEM *)a;
    SMEM *pb = (SMEM *)b;

    if (pa->rid < pb->rid) return -1;
    if (pa->rid > pb->rid) return 1;

    if (pa->start_idx < pb->start_idx) return -1;
    if (pa->start_idx > pb->start_idx) return 1;

    if (pa->end_idx < pb->end_idx) return -1;
    if (pa->end_idx > pb->end_idx) return 1;

    return 0;
}

static inline uint32_t smem_seed_len(const SMEM *s)
{
    return (uint32_t)(s->end_idx - s->start_idx + 1);
}

static inline uint64_t finalize_3step_rbeg_from_raw(
    const ThreeStepMapInfo *info,
    uint64_t raw,
    const SMEM *s)
{
    const uint64_t twoL = 2ULL * info->L;
    const uint32_t slen = smem_seed_len(s);

    if (slen == 0) return UINT64_MAX;
    if (raw >= twoL) return UINT64_MAX;

    if (raw + slen > twoL) return UINT64_MAX;

    if (s->seed_strand == 1) {
        return twoL - raw - slen;
    }

    return raw;
}

void sort_smems_for_read(SMEM *matchArray, int64_t num_smem)
{
    qsort(matchArray, num_smem, sizeof(SMEM), rosaseed_compare_smem);
}

#if SA_COMPRESSION_FACTOR_POWER > 0

static inline int bwt_symbol_at_3step(uint64_t pos)
{
    uint64_t blk = pos >> 5;
    uint32_t off = (uint32_t)(pos & 31);
    uint32_t bit = 1u << (31 - off);

    for (int s = 0; s < ALPHABET_SIZE; ++s) {
        if (cp_occ[blk].one_hot[s] & bit) {
            return s;
        }
    }

    return -1;
}

static inline uint64_t LF_step_3step(uint64_t pos)
{
    if (pos == (uint64_t)sentinel_index) {
        return 0;
    }

    const char *blk = (const char *)&cp_occ[pos >> 5];
    for (int i = 0; i < (int)sizeof(cp_occ32_t); i += 64)
        __builtin_prefetch(blk + i, 0, 1);

    int sym = bwt_symbol_at_3step(pos);

    if (sym < 0) {
        return 0;
    }

    uint64_t occ_excl = 0;
    GET_OCC32(pos, sym, occ_excl);

    return c_vec[sym] + occ_excl;
}

static inline uint64_t get_sa_entry_compressed_3step(uint64_t pos)
{
    uint64_t steps = 0;
    uint64_t orig_pos = pos;

    while ((pos & SA_INDEX_AND_SAMPLE) != 0) {
        pos = LF_step_3step(pos);
        ++steps;
    }

    uint64_t idx = pos >> SA_COMPRESSION_FACTOR_POWER;

    uint64_t base =
        ((uint64_t)sa_ms_byte[idx] << 32) |
        (uint64_t)sa_ls_word[idx];

    uint64_t val = base + steps;

    if (val >= BWT_SIZE_REFERENCE_SIZE) {
        val -= BWT_SIZE_REFERENCE_SIZE;
    }

#ifdef DEBUG_SA_DECOMP
    if (val >= BWT_SIZE_REFERENCE_SIZE) {
        fprintf(stderr,
            "[3STEP_SA_DECOMP_FAIL] orig_rank=%llu sampled_pos=%llu idx=%llu "
            "base=%llu steps=%llu val=%llu limit=%llu sentinel=%d\n",
            (unsigned long long)orig_pos,
            (unsigned long long)pos,
            (unsigned long long)idx,
            (unsigned long long)base,
            (unsigned long long)steps,
            (unsigned long long)val,
            (unsigned long long)BWT_SIZE_REFERENCE_SIZE,
            sentinel_index);
    }
#endif

    return val;
}

#endif

static inline __attribute__((always_inline))
uint64_t sa_rank_to_3step_pos_fast(uint64_t rank)
{
#if SA_COMPRESSION_FACTOR_POWER == 0
    return ((uint64_t)sa_ms_byte[rank] << 32) |
           (uint64_t)sa_ls_word[rank];
#else
    return get_sa_entry_compressed_3step(rank);
#endif
}

uint64_t reconstruct_ref_base_index(uint64_t sa_rank_low)
{
    const uint64_t combined = sa_rank_to_3step_pos_fast(sa_rank_low);

    if (combined == 0)
        return BWT_SIZE_REFERENCE_SIZE - 1;

    return combined - 1;
}

/* jump-table entry: bit 63 = width 1; bits 62..34 = width (29 bits); bits 32..0 = SA start (33 bits) */
void extract_jump_bounds(uint64_t jump_entry, uint64_t *l, uint64_t *h, uint64_t *diff)
{
    *l = jump_entry & 0x1FFFFFFFFULL;
    *diff = ((jump_entry >> 63) & 1) ? 1 : ((jump_entry >> 34) & 0x1FFFFFFF);
    *h = *l + *diff;
}

   static inline __attribute__((always_inline))
   uint64_t unique_seed_to_bwa_rbeg_3step_fast(
       const ThreeStepMapInfo *info,
       const SMEM *s)
   {
       if (!s->unique_flag)
           return UINT64_MAX;

       const uint64_t sym_pos = s->unique_leftmost_symbol_pos;
       const uint8_t off = s->unique_leftmost_base_off;

       if (off > 2)
           return UINT64_MAX;

       uint64_t raw_sym = translate_3step_symbol_to_base4_raw(info, sym_pos);
       if (raw_sym == UINT64_MAX)
           return UINT64_MAX;

       uint64_t raw = raw_sym + (uint64_t)off;

    uint64_t rbeg = finalize_3step_rbeg_from_raw(info, raw, s);

#ifdef DEBUG_RS3_MAT
    fprintf(stderr,
        "[INT_MAT_UNIQ] qbeg=%d qend=%d len=%u strand=%u "
        "low=%llu width=%d unique=%d "
        "leftsym=%llu off=%u raw_sym=%llu raw=%llu rbeg=%llu\n",
        s->start_idx,
        s->end_idx,
        smem_seed_len(s),
        s->seed_strand,
        (unsigned long long)s->low_ptr_read,
        s->smem_score,
        s->unique_flag,
        (unsigned long long)sym_pos,
        (unsigned)off,
        (unsigned long long)raw_sym,
        (unsigned long long)raw,
        (unsigned long long)rbeg);
#endif

    return rbeg;
   }

   uint32_t materialize_seed_rbegs_3step(
       const ThreeStepMapInfo *info,
       const SMEM *s,
       uint32_t max_occ,
       int64_t *rbeg_out)
   {
       if (!info || !s || !rbeg_out || max_occ == 0)
           return 0;

       if (s->unique_flag) {
           uint64_t rbeg = unique_seed_to_bwa_rbeg_3step_fast(info, s);
           if (rbeg == UINT64_MAX)
               return 0;

           rbeg_out[0] = (int64_t)rbeg;

   #ifdef DEBUG_3STEP_COORDS
           fprintf(stderr,
               "[3STEP_UNIQUE] sym=%llu off=%u rbeg=%llu "
               "qbeg=%d qend=%d len=%u strand=%u\n",
               (unsigned long long)s->unique_leftmost_symbol_pos,
               (unsigned)s->unique_leftmost_base_off,
               (unsigned long long)rbeg,
               s->start_idx,
               s->end_idx,
               smem_seed_len(s),
               s->seed_strand);
   #endif

           return 1;
       }

       const uint32_t width = (uint32_t)s->smem_score;
       if (width == 0)
           return 0;

       const uint64_t start_rank = (uint64_t)s->low_ptr_read;

       const uint32_t step = (width > max_occ) ? (width / max_occ) : 1;
       const uint64_t twoL = 2ULL * info->L;
       const uint32_t slen = smem_seed_len(s);
       const int is_rc = (s->seed_strand == 1);

       uint32_t out_count = 0;

       for (uint32_t k = 0; k < width && out_count < max_occ; k += step) {
           const uint64_t rank = start_rank + (uint64_t)k;

   #if SA_COMPRESSION_FACTOR_POWER == 0
           __builtin_prefetch(&sa_ls_word[rank + 32], 0, 1);
           __builtin_prefetch(&sa_ms_byte[rank + 64], 0, 1);
   #endif

           uint64_t sym_pos = sa_rank_to_3step_pos_fast(rank);

           uint64_t raw = translate_3step_symbol_to_base4_raw(info, sym_pos);
           if (raw == UINT64_MAX)
               continue;

           if (slen == 0) continue;
           if (raw >= twoL) continue;
           if (raw + (uint64_t)slen > twoL) continue;

           uint64_t rbeg = is_rc
                         ? (twoL - raw - (uint64_t)slen)
                         : raw;

#ifdef DEBUG_RS3_MAT
            if (out_count < 20) {
                fprintf(stderr,
                    "[INT_MAT_NONUNIQ] qbeg=%d qend=%d len=%u strand=%u "
                    "low=%llu width=%u k=%u rank=%llu "
                    "sa_val=%llu sym_pos=%llu raw=%llu rbeg=%llu\n",
                    s->start_idx,
                    s->end_idx,
                    slen,
                    s->seed_strand,
                    (unsigned long long)s->low_ptr_read,
                    width,
                    k,
                    (unsigned long long)rank,
                    (unsigned long long)sa_rank_to_3step_pos_fast(rank),
                    (unsigned long long)sym_pos,
                    (unsigned long long)raw,
                    (unsigned long long)rbeg);
            }
#endif

           rbeg_out[out_count++] = (int64_t)rbeg;
       }

       return out_count;
   }

   uint32_t materialize_read_rbegs_3step(
       const ThreeStepMapInfo *info,
       const SMEM *smems,
       uint32_t n_sm,
       uint32_t max_occ,
       int64_t *rbeg_out,
       uint32_t *seed_offsets,
       uint32_t *seed_counts)
   {
       if (!info || !smems || !rbeg_out || !seed_offsets || !seed_counts)
           return 0;

       uint32_t total_hits = 0;

       for (uint32_t i = 0; i < n_sm; ++i) {
           seed_offsets[i] = total_hits;

           uint32_t n_hits = materialize_seed_rbegs_3step(
               info,
               &smems[i],
               max_occ,
               &rbeg_out[total_hits]);

           seed_counts[i] = n_hits;
           total_hits += n_hits;
       }

       return total_hits;
   }

   #ifndef LIKELY
   #define LIKELY(x)   __builtin_expect(!!(x), 1)
   #define UNLIKELY(x) __builtin_expect(!!(x), 0)
   #endif

   uint64_t sal_touch_nonunique_seeds_3step(
       const ThreeStepMapInfo *info,
       const SMEM *smems,
       uint64_t n_sm)
   {
       uint64_t checksum = 0;

       for (uint64_t i = 0; i < n_sm; ++i) {
           const SMEM *s = &smems[i];
           const uint32_t width = (uint32_t)s->smem_score;

           if (LIKELY(width <= 1)) {
               uint64_t rbeg = unique_seed_to_bwa_rbeg_3step_fast(info, s);
               if (rbeg != UINT64_MAX)
                   checksum += rbeg;
               continue;
           }

           uint64_t r = (uint64_t)s->low_ptr_read;

           for (uint32_t k = 0; k < width; ++k, ++r) {
   #if SA_COMPRESSION_FACTOR_POWER == 0
               __builtin_prefetch(&sa_ls_word[r + 32], 0, 1);
               __builtin_prefetch(&sa_ms_byte[r + 64], 0, 1);
   #endif

               uint64_t sym_pos = sa_rank_to_3step_pos_fast(r);

               uint64_t raw = translate_3step_symbol_to_base4_raw(info, sym_pos);
               if (raw == UINT64_MAX)
                   continue;

               uint64_t rbeg = finalize_3step_rbeg_from_raw(info, raw, s);
               if (rbeg != UINT64_MAX)
                   checksum += rbeg;
           }
       }

       return checksum;
   }
