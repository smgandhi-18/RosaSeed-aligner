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
#include "bwa.h"

static inline __attribute__((always_inline))
uint64_t compute_jumpN_from_base4(const uint8_t *pat4,
                                    int seed_end_base,
                                    int jump_len_nt)
{
    uint64_t addr = 0;
    int b = seed_end_base;

    for (int k = 0; k < jump_len_nt; ++k, --b) {
        if (b < 0 || pat4[b] >= 4) return UINT64_MAX;
        uint8_t nt = pat4[b];
        addr |= ((uint64_t)nt) << (2 * k);
    }
    return addr;
}

static inline __attribute__((always_inline))
int jump_addr_is_valid(uint64_t addr) { return addr != UINT64_MAX; }

static inline __attribute__((always_inline))
int fm_step3_b4(const uint8_t *pat4,
                int *read_idx_base,
                uint64_t *l,
                uint64_t *h)
{
    int i = *read_idx_base;

    if (i < 2)
        return 0;

    uint8_t right  = pat4[i];
    uint8_t middle = pat4[i - 1];
    uint8_t left   = pat4[i - 2];

    if (right >= 4 || middle >= 4 || left >= 4)
        return 0;

    base64_t sym = (base64_t)((left << 4) | (middle << 2) | right);

    uint64_t L2 = *l;
    uint64_t H2 = *h;

    fm_index_mapping_backward_search(&L2, &H2, sym);

    if (L2 >= H2)
        return 0;

    *l = L2;
    *h = H2;

    *read_idx_base = i - 3;

    return 1;
}

static inline __attribute__((always_inline))
int ref_walk_pairwise_back_b4(
    uint8_t *pat,
    int left_base_idx,
    uint64_t ref_pos_rightbase,
    int *mismatch_base,
    uint64_t *ref_after,
    int *new_read_idx_base,
    int need_at_least,
    int *reached_target,
    uint64_t *leftmost_sym,
    uint8_t  *leftmost_off)
{
    *mismatch_base = -1;
    *reached_target = 0;

    uint64_t r = ref_pos_rightbase;
    int matched = 0;
    int i = left_base_idx;

    uint64_t best_sym = r + 1;
    uint8_t  best_off = 0;

    for (; i >= 2; i -= 3) {
        uint8_t sym64 = REF_AT(r);

        uint8_t right  =  sym64       & 0x3;
        uint8_t middle = (sym64 >> 2) & 0x3;
        uint8_t left   = (sym64 >> 4) & 0x3;

        if (right != pat[i]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = i;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }
        ++matched;
        best_sym = r;
        best_off = 2;

        if (need_at_least > 0 && matched >= need_at_least) {
            *reached_target = 1;
            *ref_after = r;
            *new_read_idx_base = i - 1;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        if (middle != pat[i - 1]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = i - 1;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }
        ++matched;
        best_sym = r;
        best_off = 1;

        if (need_at_least > 0 && matched >= need_at_least) {
            *reached_target = 1;
            *ref_after = r;
            *new_read_idx_base = i - 2;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        if (left != pat[i - 2]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = i - 2;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }
        ++matched;
        best_sym = r;
        best_off = 0;

        if (need_at_least > 0 && matched >= need_at_least) {
            *reached_target = 1;
            *ref_after = r;
            *new_read_idx_base = i - 3;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        /* text position 0: nothing further to the left */
        if (r == 0) {
            *ref_after = UINT64_MAX;
            *new_read_idx_base = i - 3;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        --r;
    }

    if (i < 0) {
        *ref_after = r;
        *new_read_idx_base = -1;
        *leftmost_sym = best_sym;
        *leftmost_off = best_off;
        if (need_at_least > 0 && matched >= need_at_least)
            *reached_target = 1;
        return matched;
    }

    if (i == 0) {
        uint8_t sym64 = REF_AT(r);
        uint8_t right = sym64 & 0x3;

        if (right != pat[0]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = 0;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        ++matched;
        best_sym = r;
        best_off = 2;

        *ref_after = r;
        *new_read_idx_base = -1;
        *leftmost_sym = best_sym;
        *leftmost_off = best_off;
        if (need_at_least > 0 && matched >= need_at_least)
            *reached_target = 1;
        return matched;
    }

    {
        uint8_t sym64 = REF_AT(r);
        uint8_t right  =  sym64       & 0x3;
        uint8_t middle = (sym64 >> 2) & 0x3;

        if (right != pat[1]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = 1;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        ++matched;
        best_sym = r;
        best_off = 2;

        if (need_at_least > 0 && matched >= need_at_least) {
            *reached_target = 1;
            *ref_after = r;
            *new_read_idx_base = 0;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        if (middle != pat[0]) {
            *mismatch_base = (int)r;
            *ref_after = r;
            *new_read_idx_base = 0;
            *leftmost_sym = best_sym;
            *leftmost_off = best_off;
            return matched;
        }

        ++matched;
        best_sym = r;
        best_off = 1;

        *ref_after = r;
        *new_read_idx_base = -1;
        *leftmost_sym = best_sym;
        *leftmost_off = best_off;
        if (need_at_least > 0 && matched >= need_at_least)
            *reached_target = 1;
        return matched;
    }
}

static inline __attribute__((always_inline))
int next_pivot_after_seed_base(int seed_end_base,
                                int seed_len_bases,
                                int emitted,
                                const uint8_t *pat4)
{
    DEBUG_PRINTF("[next_pivot] seed_end_base=%d seed_len=%d emitted=%d\n",
                seed_end_base, seed_len_bases, emitted);

    int backoff_bases =
        emitted ? (seed_len_bases > 0 ? seed_len_bases : 1)
                : 1;

    int next_base = seed_end_base - backoff_bases;

    while (next_base >= 0 && pat4[next_base] >= 4)
        next_base--;

    if (next_base < 0) return -1;

    DEBUG_PRINTF("[next_pivot] backoff=%d -> next_base=%d\n",
                backoff_bases, next_base);
    return next_base;
}

   void phaseB_3step(
    uint8_t shortread_pattern[],
    SMEM *matchArray,
    uint64_t *total_smem,
    int *rid,
    int *min_intv,
    int *chosen_strand,
    int read_len)
{
    const int     min_seed_bc  = g_min_seed_len_BC;
    const int     num_pivots   = g_num_pivots_B;

    const int read_len_bases = read_len;
    const int pivot_spacing  = read_len_bases / num_pivots;

    int pivots[num_pivots];

    for (int i = 0; i < num_pivots; ++i) {
        pivots[i] = (read_len_bases - 1) - i * pivot_spacing;
    }

    uint64_t addr[num_pivots];
    for (int i = 0; i < num_pivots; ++i) {
        int seed_end_base = pivots[i];

        if (seed_end_base < JT_LEN_NT_3STEP - 1) {
            addr[i] = UINT64_MAX;
            continue;
        }

        short_read_len = seed_end_base;
        addr[i] = compute_jumpN_from_base4(shortread_pattern,
                                           seed_end_base,
                                           JT_LEN_NT_3STEP);
        if (jump_addr_is_valid(addr[i]))
            __builtin_prefetch(&jump_pointers[addr[i]], 0, 1);
    }

    typedef struct {
        int      pivot_base;
        int      valid;
        int      active;
        uint64_t l, h, diff;
        int      seed_end_base;
        int      seed_len_bases;
        int      read_idx_base;
        uint64_t ref_after;
        uint64_t leftmost_sym_tmp;
        uint8_t  leftmost_off_tmp;
        int      phase;
        int      unique_at_jump;
    } P3Slot;

    P3Slot p3slots[num_pivots];
    int n_active = 0;

    for (int i = 0; i < num_pivots; ++i) {
        p3slots[i].valid            = 0;
        p3slots[i].active           = 0;
        p3slots[i].l                = 0;
        p3slots[i].h                = 0;
        p3slots[i].diff             = 0;
        p3slots[i].seed_len_bases   = 0;
        p3slots[i].read_idx_base    = 0;
        p3slots[i].ref_after        = RS_POS_UNSET;
        p3slots[i].leftmost_sym_tmp = 0;
        p3slots[i].leftmost_off_tmp = 0;
        p3slots[i].phase            = 0;
        p3slots[i].unique_at_jump   = 0;
    }

    for (int i = 0; i < num_pivots; ++i) {
        int pivot_base = pivots[i];
        if (pivot_base < JT_LEN_NT_3STEP - 1) continue;
        if (pivot_base + 1 < min_seed_bc)      continue;
        if (addr[i] == UINT64_MAX)              continue;

        uint64_t jp = jump_pointers[addr[i]];
        uint64_t l, h, diff;
        extract_jump_bounds(jp, &l, &h, &diff);
        if (l >= h) continue;

        p3slots[i].valid            = 1;
        p3slots[i].active           = 1;
        p3slots[i].pivot_base       = pivot_base;
        p3slots[i].l                = l;
        p3slots[i].h                = h;
        p3slots[i].diff             = diff;
        p3slots[i].seed_end_base    = pivot_base;
        p3slots[i].seed_len_bases   = JT_LEN_NT_3STEP;
        p3slots[i].read_idx_base    = pivot_base - JT_LEN_NT_3STEP;
        p3slots[i].ref_after        = RS_POS_UNSET;
        p3slots[i].leftmost_sym_tmp = 0;
        p3slots[i].leftmost_off_tmp = 0;
        p3slots[i].phase            = 0;
        p3slots[i].unique_at_jump   = 0;

        RS3_PREFETCH_OCC(l, h, shortread_pattern, pivot_base - JT_LEN_NT_3STEP);
        n_active++;
    }

    while (n_active > 0) {
        for (int i = 0; i < num_pivots; ++i) {
            P3Slot *sl = &p3slots[i];
            if (!sl->active) continue;

            if (sl->phase == 0) {
                if (sl->diff == 1) {
                    sl->unique_at_jump = 1;
                    sl->phase = 2;
                    sl->active = 0; n_active--;
                    continue;
                }
                sl->unique_at_jump = 0;
                sl->phase = 1;
                continue;
            }

            if (sl->phase == 1) {
                uint64_t L_before   = sl->l;
                uint64_t H_before   = sl->h;
                int      idx_before = sl->read_idx_base;

                int step_ok = fm_step3_b4(shortread_pattern,
                                          &sl->read_idx_base, &sl->l, &sl->h);

#ifdef TRY_FOUR_CASES_ON_FAIL
                if (!step_ok && idx_before > 0) {
                    uint64_t bestL = L_before, bestH = H_before;
                    int rescue = fm_rescue_left_b4(
                        shortread_pattern, idx_before,
                        L_before, H_before, &bestL, &bestH);
                    if (rescue) {
                        sl->l = bestL; sl->h = bestH;
                        sl->read_idx_base = idx_before - 1;
                        sl->seed_len_bases += 1;
                        sl->phase = 2;
                        sl->active = 0; n_active--;
                        continue;
                    }
                }
#endif
                if (!step_ok) {
                    sl->l = L_before; sl->h = H_before;
                    sl->read_idx_base = idx_before;
                    sl->phase = 2;
                    sl->active = 0; n_active--;
                    continue;
                }

                sl->seed_len_bases += BASES_PER_SYM;
                sl->diff = sl->h - sl->l;

                if (sl->diff < (uint64_t)(*min_intv) && sl->seed_len_bases >= min_seed_bc) {
                    if (sl->diff == 1 && sl->ref_after == RS_POS_UNSET) {
                        sl->ref_after = reconstruct_ref_base_index(sl->l);
                        sl->leftmost_sym_tmp = sl->ref_after + 1;
                        sl->leftmost_off_tmp = 0;
                    }
                    sl->phase = 2;
                    sl->active = 0; n_active--;
                    continue;
                }

                if (sl->diff == 1) {
                    uint64_t ref_pos = reconstruct_ref_base_index(sl->l);
                    int mismatch_base = -1, new_read_idx = sl->read_idx_base, reached = 0;
                    uint64_t ref_after_tmp = 0;
                    sl->leftmost_sym_tmp = ref_pos + 1;
                    sl->leftmost_off_tmp = 0;

                    int need = min_seed_bc - sl->seed_len_bases;
                    if (need < 0) need = 0;

                    int matched = ref_walk_pairwise_back_b4(
                        shortread_pattern,
                        sl->read_idx_base,
                        ref_pos,
                        &mismatch_base,
                        &ref_after_tmp,
                        &new_read_idx,
                        need,
                        &reached,
                        &sl->leftmost_sym_tmp,
                        &sl->leftmost_off_tmp);

                    sl->seed_len_bases += matched;
                    sl->read_idx_base   = new_read_idx;
                    sl->ref_after       = ref_after_tmp;
                    sl->phase = 2;
                    sl->active = 0; n_active--;
                    continue;
                }

                if (sl->read_idx_base < 0) {
                    sl->phase = 2;
                    sl->active = 0; n_active--;
                    continue;
                }

                RS3_PREFETCH_OCC(sl->l, sl->h, shortread_pattern, sl->read_idx_base);
                continue;
            }

            sl->active = 0; n_active--;
        }
    }

    for (int i = 0; i < num_pivots; ++i) {
        P3Slot *sl = &p3slots[i];
        if (!sl->valid) continue;

        int      pivot_base     = sl->pivot_base;
        int      seed_end_base  = sl->seed_end_base;
        int      seed_len_bases = sl->seed_len_bases;
        int      read_idx_base  = sl->read_idx_base;
        uint64_t l              = sl->l;
        uint64_t h              = sl->h;
        uint64_t ref_after      = sl->ref_after;
        uint64_t leftmost_sym_tmp = sl->leftmost_sym_tmp;
        uint8_t  leftmost_off_tmp = sl->leftmost_off_tmp;

        if (sl->unique_at_jump) {
            uint64_t ref_pos = l - 1;
            int mismatch_base = -1, new_read_idx = read_idx_base, reached = 0;
            uint64_t ref_after_tmp = ref_pos;

            if (read_idx_base >= 0 && l > 0) {
                int need = min_seed_bc - seed_len_bases;
                if (need < 0) need = 0;

                int matched = ref_walk_pairwise_back_b4(
                    shortread_pattern,
                    read_idx_base,
                    ref_pos,
                    &mismatch_base,
                    &ref_after_tmp,
                    &new_read_idx,
                    need,
                    &reached,
                    &leftmost_sym_tmp,
                    &leftmost_off_tmp);

                seed_len_bases += matched;
                read_idx_base   = new_read_idx;
                ref_after       = ref_after_tmp;
            } else {
                ref_after = ref_pos;
            }
        }

        uint64_t diff = h - l;

        int emitted = 0;
        if (seed_len_bases >= min_seed_bc &&
            l < h &&
            (h - l) < (uint64_t)(*min_intv) &&
            RS_SMEM_FULL(*total_smem))
            RS_SMEM_WARN_ONCE("Phase B");
        if (seed_len_bases >= min_seed_bc &&
            l < h &&
            (h - l) < (uint64_t)(*min_intv) &&
            !RS_SMEM_FULL(*total_smem))
        {
            SMEM *s = &matchArray[*total_smem];
            s->rid = *rid;

            int start_idx = seed_end_base - (seed_len_bases - 1);
            if (start_idx < 0) start_idx = 0;
            int end_idx = seed_end_base;
            if (end_idx >= read_len_bases) end_idx = read_len_bases - 1;

            if (*chosen_strand == 0) {
                s->start_idx = start_idx;
                s->end_idx   = end_idx;
            } else {
                int f_start = (read_len_bases - 1) - end_idx;
                int f_end   = (read_len_bases - 1) - start_idx;
                s->start_idx = f_start;
                s->end_idx   = f_end;
            }

            s->unique_flag        = (h - l == 1);
            s->unique_ref_pointer = (h - l == 1) ? (ref_after + 1) : 0;
            s->unique_leftmost_symbol_pos = (h - l == 1) ? leftmost_sym_tmp : 0;
            s->unique_leftmost_base_off   = (h - l == 1) ? leftmost_off_tmp : 0;
            s->low_ptr_read    = l;
            s->low_ptr_rc_read = INT_MAX;
            s->smem_score      = (int)(h - l);
            s->seed_strand     = (uint8_t)(*chosen_strand);

#ifdef DEBUG_SANITY
            int computed_len = s->end_idx - s->start_idx + 1;
            if (computed_len != seed_len_bases) {
                fprintf(stderr,
                        "[SANITY-FAIL P3] rid=%d pivot_base=%d start=%d end=%d "
                        "expected_len=%d got_len=%d\n",
                        s->rid, pivot_base, s->start_idx, s->end_idx,
                        seed_len_bases, computed_len);
                exit(EXIT_FAILURE);
            }
#endif
            (*total_smem)++;
            emitted = 1;
        }

        (void)emitted;
        (void)pivot_base;
        (void)diff;
    }
}
