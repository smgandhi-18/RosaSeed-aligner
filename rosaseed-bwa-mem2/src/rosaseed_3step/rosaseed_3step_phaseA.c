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
#include <string.h>
#include "seeding_kernel.h"
#include "file_dec.h"
#include "load_data.h"
#include "macros.h"
#include "profiling.h"
#include "read_init.h"
#include "bwa.h"
#include "helper_functions.h"
#include "phaseI_3step_slot_state.h"

int short_read_len;
extern uint64_t counter_readunique_after1stjump;

static inline __attribute__((always_inline))
int next_pivot_after_seed_base(int seed_end_base, int seed_len_bases, int emitted,
                               const uint8_t *pat4)
{
    DEBUG_PRINTF("[next_pivot] seed_end_base=%d seed_len=%d emitted=%d\n",
                 seed_end_base, seed_len_bases, emitted);
    int backoff_bases =
        emitted ? (seed_len_bases > 0 ? seed_len_bases : 1) : 1;
    int next_base = seed_end_base - backoff_bases - (emitted ? 0 : 1);

    while (next_base >= 0 && pat4[next_base] >= 4)
        next_base--;

    if (next_base < 0) return -1;
    DEBUG_PRINTF("[next_pivot] backoff=%d -> next_base=%d\n", backoff_bases, next_base);
    return next_base;
}

static inline __attribute__((always_inline))
int ref_walk_pairwise_back_b4(
    uint8_t *pat, int left_base_idx, uint64_t ref_pos_rightbase,
    int *mismatch_base, uint64_t *ref_after, int *new_read_idx_base,
    uint64_t *leftmost_sym, uint8_t *leftmost_off)
{
    *mismatch_base = -1;
    uint64_t r = ref_pos_rightbase;
    int matched = 0;
    int i = left_base_idx;
    uint64_t best_sym = r + 1;
    uint8_t  best_off = 0;

    for (; i >= 2; i -= 3) {
        uint8_t sym64  = REF_AT(r);
        uint8_t right  =  sym64       & 0x3;
        uint8_t middle = (sym64 >> 2) & 0x3;
        uint8_t left   = (sym64 >> 4) & 0x3;

        if (right != pat[i]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = i; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 2;

        if (middle != pat[i - 1]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = i - 1; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 1;

        if (left != pat[i - 2]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = i - 2; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 0;
        /* text position 0: nothing further to the left */
        if (r == 0) {
            *ref_after = UINT64_MAX; *new_read_idx_base = i - 3;
            *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        --r;
    }

    if (i < 0) {
        *ref_after = r; *new_read_idx_base = -1;
        *leftmost_sym = best_sym; *leftmost_off = best_off;
        return matched;
    }
    if (i == 0) {
        uint8_t sym64 = REF_AT(r);
        uint8_t right = sym64 & 0x3;
        if (right != pat[0]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = 0; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 2;
        *ref_after = r; *new_read_idx_base = -1;
        *leftmost_sym = best_sym; *leftmost_off = best_off;
        return matched;
    }
    {
        uint8_t sym64  = REF_AT(r);
        uint8_t right  =  sym64       & 0x3;
        uint8_t middle = (sym64 >> 2) & 0x3;
        if (right != pat[1]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = 1; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 2;
        if (middle != pat[0]) {
            *mismatch_base = (int)r; *ref_after = r;
            *new_read_idx_base = 0; *leftmost_sym = best_sym; *leftmost_off = best_off;
            return matched;
        }
        ++matched; best_sym = r; best_off = 1;
        *ref_after = r; *new_read_idx_base = -1;
        *leftmost_sym = best_sym; *leftmost_off = best_off;
        return matched;
    }
}

static inline __attribute__((always_inline))
uint64_t compute_jumpN_from_base4(const uint8_t *pat4, int seed_end_base, int jump_len_nt)
{
    uint64_t addr = 0;
    int b = seed_end_base;
    for (int k = 0; k < jump_len_nt; ++k, --b) {
        if (b < 0 || pat4[b] >= 4) return UINT64_MAX;
        addr |= ((uint64_t)pat4[b]) << (2 * k);
    }
    return addr;
}

static inline __attribute__((always_inline))
int jump_addr_is_valid(uint64_t addr) { return addr != UINT64_MAX; }

static inline __attribute__((always_inline))
int fm_step3_b4(const uint8_t *pat4, int *read_idx_base, uint64_t *l, uint64_t *h)
{
    int i = *read_idx_base;
    if (i < 2) return 0;

    uint8_t right  = pat4[i];
    uint8_t middle = pat4[i - 1];
    uint8_t left   = pat4[i - 2];

    if (right >= 4 || middle >= 4 || left >= 4) return 0;

    base64_t sym = (base64_t)((left << 4) | (middle << 2) | right);

    uint64_t L2 = *l, H2 = *h;
    fm_index_mapping_backward_search(&L2, &H2, sym);
    if (L2 >= H2) return 0;

    *l = L2; *h = H2;
    *read_idx_base = i - 3;
    return 1;
}

void phaseA_3step(
    SMEM *matchArray, uint64_t *numberofSMEMs, int *read_counter,
    base64_t f_pattern[], base64_t rc_pattern[], int *chosen_strand, int read_len)
{
    const int read_len_bases = read_len;
    const int E0 = read_len_bases - 1;
    const int min_seed_a = g_min_seed_len_A;
    const int phase1_cap = g_phase1_cap;

    uint64_t l_f = 0, h_f = 0, diff_f = 0;
    uint64_t l_r = 0, h_r = 0, diff_r = 0;
    uint8_t tail_f = 0, tail_r = 0;

#ifdef ENABLE_F_RC_CHOICE
    uint64_t addr_f = compute_jumpN_from_base4(f_pattern, E0, JT_LEN_NT_3STEP);
    uint64_t jp_f = jump_addr_is_valid(addr_f) ? jump_pointers[addr_f] : 0;
    extract_jump_bounds(jp_f, &l_f, &h_f, &diff_f);

    uint64_t addr_r = compute_jumpN_from_base4(rc_pattern, E0, JT_LEN_NT_3STEP);
    uint64_t jp_r = jump_addr_is_valid(addr_r) ? jump_pointers[addr_r] : 0;
    extract_jump_bounds(jp_r, &l_r, &h_r, &diff_r);

    const int use_rc = (diff_r > 0 && (diff_f == 0 || diff_r < diff_f));
    *chosen_strand = use_rc;
    base64_t *pat = use_rc ? rc_pattern : f_pattern;
    uint64_t l0 = use_rc ? l_r : l_f;
    uint64_t h0 = use_rc ? h_r : h_f;
    uint64_t d0 = h0 - l0;
    uint8_t  t0 = 0;
#else
    const int use_rc = 0;
    *chosen_strand = 0;
    base64_t *pat = f_pattern;
    uint64_t addr_f = compute_jumpN_from_base4(f_pattern, E0, JT_LEN_NT_3STEP);
    uint64_t jp_f = jump_addr_is_valid(addr_f) ? jump_pointers[addr_f] : 0;
    uint64_t l0 = 0, h0 = 0, d0 = 0;
    extract_jump_bounds(jp_f, &l0, &h0, &d0);
    d0 = h0 - l0;
    uint8_t t0 = 0;
#endif

    DEBUG_PRINTF("[phase1] strand=%s E0=%d first_jump: L=%lu H=%lu diff=%lu\n",
                 use_rc ? "RC" : "FWD", E0,
                 (unsigned long)l0, (unsigned long)h0, (unsigned long)d0);

    int pivot_base = E0;
    int first_iter = 1;
    uint64_t l = 0, h = 0, diff = 0;
    uint8_t tail_b = 0;

    while (pivot_base >= JT_LEN_NT_3STEP - 1) {
        if ((pivot_base + 1) < min_seed_a) break;

        if (first_iter) {
            l = l0; h = h0; diff = d0; tail_b = t0;
            first_iter = 0;
        } else {
            tail_b = 0;
            int seed_end_base = pivot_base;
            uint64_t addr = compute_jumpN_from_base4(pat, seed_end_base, JT_LEN_NT_3STEP);
            uint64_t jp = jump_addr_is_valid(addr) ? jump_pointers[addr] : 0;
            extract_jump_bounds(jp, &l, &h, &diff);
        }

        int seed_end_base  = pivot_base;
        int seed_len_bases = JT_LEN_NT_3STEP;
        int read_idx_base  = pivot_base - JT_LEN_NT_3STEP;
        uint64_t ref_after = RS_POS_UNSET;
        uint64_t leftmost_sym_tmp = 0;
        uint8_t  leftmost_off_tmp = 0;

        if (diff == 1) {
#ifdef ENABLE_COUNTERS
            counter_readunique_after1stjump++;
#endif
            uint64_t ref_pos = l - 1;
            int mismatch_base = -1, new_read_idx = read_idx_base;
            uint64_t ref_after_tmp = ref_pos;

            if (read_idx_base >= 0 && l > 0) {
                int matched = ref_walk_pairwise_back_b4(
                    pat, read_idx_base, ref_pos,
                    &mismatch_base, &ref_after_tmp, &new_read_idx,
                    &leftmost_sym_tmp, &leftmost_off_tmp);
                seed_len_bases += matched;
                read_idx_base = new_read_idx;
                ref_after = ref_after_tmp;
            } else {
                ref_after = ref_pos;
            }

            int emitted = 0;
            if (seed_len_bases >= min_seed_a && RS_SMEM_FULL(*numberofSMEMs))
                RS_SMEM_WARN_ONCE("Phase A");
            if (seed_len_bases >= min_seed_a && !RS_SMEM_FULL(*numberofSMEMs)) {
                emitted = 1;
                SMEM *s = &matchArray[*numberofSMEMs];
                s->rid = *read_counter;
                int start_idx = seed_end_base - (seed_len_bases - 1);
                if (start_idx < 0) start_idx = 0;
                int end_idx = seed_end_base;
                if (end_idx >= read_len_bases) end_idx = read_len_bases - 1;
                if (*chosen_strand == 0) { s->start_idx = start_idx; s->end_idx = end_idx; }
                else {
                    s->start_idx = (read_len_bases - 1) - end_idx;
                    s->end_idx   = (read_len_bases - 1) - start_idx;
                }
                s->unique_flag = true;
                s->unique_ref_pointer = ref_after + 1;
                s->unique_leftmost_symbol_pos = leftmost_sym_tmp;
                s->unique_leftmost_base_off   = leftmost_off_tmp;
                s->low_ptr_read = l; s->low_ptr_rc_read = INT_MAX;
                s->smem_score = 1; s->seed_strand = (uint8_t)(*chosen_strand);
#ifdef DEBUG_SANITY
                int computed_len = s->end_idx - s->start_idx + 1;
                if (computed_len != seed_len_bases) {
                    fprintf(stderr, "[SANITY-FAIL P1 unique@jump] rid=%d pivot=%d start=%d end=%d expected=%d got=%d\n",
                            s->rid, pivot_base, s->start_idx, s->end_idx, seed_len_bases, computed_len);
                    exit(EXIT_FAILURE);
                }
#endif
                (*numberofSMEMs)++;
            }

            pivot_base = next_pivot_after_seed_base(seed_end_base, seed_len_bases, emitted, pat);
            if (pivot_base < JT_LEN_NT_3STEP - 1) break;
            if (pivot_base + 1 < min_seed_a) break;
            continue;
        }

        while (1) {
            int step_ok = 0;
            uint64_t L_before = l, H_before = h;
            int idx_before = read_idx_base;

            step_ok = fm_step3_b4(pat, &read_idx_base, &l, &h);

#ifdef TRY_FOUR_CASES_ON_FAIL
            if (!step_ok && idx_before > 0) {
                uint64_t bestL = L_before, bestH = H_before;
                int rescue = fm_rescue_left_b4(pat, idx_before,
                                               L_before, H_before, &bestL, &bestH);
                if (rescue) {
                    l = bestL; h = bestH;
                    read_idx_base = idx_before - 1;
                    seed_len_bases += 1;
                    step_ok = 1;
                    break;
                }
            }
#endif
            if (!step_ok) {
                l = L_before; h = H_before; read_idx_base = idx_before;
                break;
            }

            seed_len_bases += BASES_PER_SYM;
            diff = h - l;

            if (diff == 1) {
                uint64_t ref_pos = reconstruct_ref_base_index(l);
                int mismatch_base = -1, new_read_idx = read_idx_base;
                uint64_t ref_after_tmp = ref_pos;
                leftmost_sym_tmp = ref_pos + 1;
                leftmost_off_tmp = 0;

                int matched = ref_walk_pairwise_back_b4(
                    pat, read_idx_base, ref_pos,
                    &mismatch_base, &ref_after_tmp, &new_read_idx,
                    &leftmost_sym_tmp, &leftmost_off_tmp);
                seed_len_bases += matched;
                read_idx_base = new_read_idx;
                ref_after = ref_after_tmp;
                break;
            }

            if (read_idx_base < 0) break;
        }

        diff = h - l;
        if (diff == 1 && ref_after == RS_POS_UNSET) {
            uint64_t ref_pos = reconstruct_ref_base_index(l);
            ref_after = ref_pos;
            leftmost_sym_tmp = ref_pos + 1;
            leftmost_off_tmp = 0;
        }

        int emitted = 0;
        if (seed_len_bases >= min_seed_a && l < h
            && (phase1_cap == 0 || h - l <= phase1_cap)
            && RS_SMEM_FULL(*numberofSMEMs))
            RS_SMEM_WARN_ONCE("Phase A");
        if (seed_len_bases >= min_seed_a && l < h
            && (phase1_cap == 0 || h - l <= phase1_cap)
            && !RS_SMEM_FULL(*numberofSMEMs)) {
            emitted = 1;
            SMEM *s = &matchArray[*numberofSMEMs];
            s->rid = *read_counter;
            int start_idx = seed_end_base - (seed_len_bases - 1);
            if (start_idx < 0) start_idx = 0;
            int end_idx = seed_end_base;
            if (end_idx >= read_len_bases) end_idx = read_len_bases - 1;
            if (*chosen_strand == 0) { s->start_idx = start_idx; s->end_idx = end_idx; }
            else {
                s->start_idx = (read_len_bases - 1) - end_idx;
                s->end_idx   = (read_len_bases - 1) - start_idx;
            }
            s->unique_flag = (h - l == 1);
            s->unique_ref_pointer          = (h - l == 1) ? (ref_after + 1) : 0;
            s->unique_leftmost_symbol_pos  = (h - l == 1) ? leftmost_sym_tmp : 0;
            s->unique_leftmost_base_off    = (h - l == 1) ? leftmost_off_tmp : 0;
            s->low_ptr_read = l; s->low_ptr_rc_read = INT_MAX;
            s->smem_score = (int)(h - l); s->seed_strand = (uint8_t)(*chosen_strand);
#ifdef DEBUG_SANITY
            int computed_len = s->end_idx - s->start_idx + 1;
            if (computed_len != seed_len_bases) {
                fprintf(stderr, "[SANITY-FAIL P1] rid=%d pivot=%d start=%d end=%d expected=%d got=%d\n",
                        s->rid, pivot_base, s->start_idx, s->end_idx, seed_len_bases, computed_len);
                exit(EXIT_FAILURE);
            }
#endif
            (*numberofSMEMs)++;
        }

        pivot_base = next_pivot_after_seed_base(seed_end_base, seed_len_bases, emitted, pat);
        if (pivot_base < JT_LEN_NT_3STEP - 1) break;
        if (pivot_base + 1 < min_seed_a) break;
    }
}

typedef struct {
    const uint8_t *pat;
    int      read_len;
    int      chosen_strand;
    int      read_counter;

    int      pivot_base;
    int      first_iter;
    uint64_t l0, h0, d0;

    int      seed_end_base;
    int      seed_len_bases;
    int      read_idx_base;
    uint64_t l, h, diff;
    uint64_t ref_after;
    uint64_t leftmost_sym_tmp;
    uint8_t  leftmost_off_tmp;

    int      phase;
    int      fm_loop_done;

    SMEM    *matchArray;
    uint64_t *numberofSMEMs;

    int      min_seed_a;
    int      phase1_cap;
    int      read_len_bases;
    uint8_t  rep_cov[RS_BATCH_MAX_READ_LEN];
} PhaseA3_PivotState;

static __thread uint16_t tl_rep_bases_3step[RS_BATCH];

const uint16_t *phaseA3_last_rep_bases(void) { return tl_rep_bases_3step; }

static void phaseA3_slot_init(
    PhaseA3_PivotState *st,
    const uint8_t *f4, const uint8_t *rc4,
    int read_len, int read_counter,
    SMEM *matchArray, uint64_t *numberofSMEMs)
{
    st->read_len = st->read_len_bases = read_len;
    st->read_counter  = read_counter;
    st->matchArray    = matchArray;
    st->numberofSMEMs = numberofSMEMs;
    st->min_seed_a    = g_min_seed_len_A;
    st->phase1_cap    = g_phase1_cap;
    st->first_iter    = 1;
    st->phase         = 0;
    st->fm_loop_done  = 0;
    st->ref_after     = RS_POS_UNSET;
    st->leftmost_sym_tmp = 0;
    st->leftmost_off_tmp = 0;
    memset(st->rep_cov, 0, sizeof st->rep_cov);

    const int E0 = read_len - 1;
    uint64_t l_f = 0, h_f = 0, diff_f = 0;
    uint64_t l_r = 0, h_r = 0, diff_r = 0;

#ifdef ENABLE_F_RC_CHOICE
    {
        uint64_t addr_f = compute_jumpN_from_base4(f4, E0, JT_LEN_NT_3STEP);
        uint64_t jp_f   = jump_addr_is_valid(addr_f) ? jump_pointers[addr_f] : 0;
        extract_jump_bounds(jp_f, &l_f, &h_f, &diff_f);
    }
    {
        uint64_t addr_r = compute_jumpN_from_base4(rc4, E0, JT_LEN_NT_3STEP);
        uint64_t jp_r   = jump_addr_is_valid(addr_r) ? jump_pointers[addr_r] : 0;
        extract_jump_bounds(jp_r, &l_r, &h_r, &diff_r);
    }
    const int use_rc = (diff_r > 0 && (diff_f == 0 || diff_r < diff_f));
    st->chosen_strand = use_rc;
    st->pat = use_rc ? rc4 : f4;
    st->l0  = use_rc ? l_r  : l_f;
    st->h0  = use_rc ? h_r  : h_f;
    st->d0  = use_rc ? diff_r : diff_f;
#else
    {
        uint64_t addr_f = compute_jumpN_from_base4(f4, E0, JT_LEN_NT_3STEP);
        uint64_t jp_f   = jump_addr_is_valid(addr_f) ? jump_pointers[addr_f] : 0;
        extract_jump_bounds(jp_f, &l_f, &h_f, &diff_f);
    }
    st->chosen_strand = 0;
    st->pat = f4;
    st->l0  = l_f; st->h0 = h_f; st->d0 = diff_f;
#endif

    st->pivot_base = E0;
    st->l = st->l0; st->h = st->h0; st->diff = st->d0;

    RS3_PREFETCH_OCC(st->l0, st->h0, st->pat, E0 - JT_LEN_NT_3STEP);
}

static int phaseA3_slot_step(PhaseA3_PivotState *st)
{
    const int min_seed_a     = st->min_seed_a;
    const int phase1_cap     = st->phase1_cap;
    const int read_len_bases = st->read_len_bases;
    const uint8_t *pat       = st->pat;

    if (st->phase == 0) {
        int pivot_base = st->pivot_base;
        if (pivot_base < JT_LEN_NT_3STEP - 1 || (pivot_base + 1) < min_seed_a) {
            st->pivot_base = -1; return 0;
        }

        if (st->first_iter) {
            st->l = st->l0; st->h = st->h0; st->diff = st->d0;
            st->first_iter = 0;
        } else {
            uint64_t addr = compute_jumpN_from_base4(pat, pivot_base, JT_LEN_NT_3STEP);
            uint64_t jp   = jump_addr_is_valid(addr) ? jump_pointers[addr] : 0;
            extract_jump_bounds(jp, &st->l, &st->h, &st->diff);
        }

        st->seed_end_base   = pivot_base;
        st->seed_len_bases  = JT_LEN_NT_3STEP;
        st->read_idx_base   = pivot_base - JT_LEN_NT_3STEP;
        st->ref_after       = RS_POS_UNSET;
        st->leftmost_sym_tmp = 0;
        st->leftmost_off_tmp = 0;
        st->fm_loop_done    = 0;

        if (st->diff == 1) {
#ifdef ENABLE_COUNTERS
            counter_readunique_after1stjump++;
#endif
            uint64_t ref_pos = st->l - 1;
            st->ref_after = ref_pos;
            st->leftmost_sym_tmp = ref_pos + 1;
            st->leftmost_off_tmp = 0;

            if (st->read_idx_base >= 0 && st->l > 0) {
                int mismatch_base = -1, new_read_idx = st->read_idx_base;
                uint64_t ref_after_tmp = ref_pos;

                int matched = ref_walk_pairwise_back_b4(
                    (uint8_t *)pat, st->read_idx_base, ref_pos,
                    &mismatch_base, &ref_after_tmp, &new_read_idx,
                    &st->leftmost_sym_tmp, &st->leftmost_off_tmp);
                st->seed_len_bases += matched;
                st->ref_after       = ref_after_tmp;
                st->read_idx_base   = new_read_idx;
            }

            int emitted = 0;
            if (st->seed_len_bases >= min_seed_a) {
                emitted = 1;
                if (RS_SMEM_FULL(*st->numberofSMEMs)) {
                    RS_SMEM_WARN_ONCE("Phase A");
                } else {
                SMEM *s = &st->matchArray[*st->numberofSMEMs];
                s->rid = st->read_counter;
                int start_idx = st->seed_end_base - (st->seed_len_bases - 1);
                if (start_idx < 0) start_idx = 0;
                int end_idx = st->seed_end_base;
                if (end_idx >= read_len_bases) end_idx = read_len_bases - 1;
                if (st->chosen_strand == 0) { s->start_idx = start_idx; s->end_idx = end_idx; }
                else {
                    s->start_idx = (read_len_bases - 1) - end_idx;
                    s->end_idx   = (read_len_bases - 1) - start_idx;
                }
                s->unique_flag = true;
                s->unique_ref_pointer         = st->ref_after + 1;
                s->unique_leftmost_symbol_pos = st->leftmost_sym_tmp;
                s->unique_leftmost_base_off   = st->leftmost_off_tmp;
                s->low_ptr_read = st->l; s->low_ptr_rc_read = INT_MAX;
                s->smem_score = 1; s->seed_strand = (uint8_t)(st->chosen_strand);
#ifdef DEBUG_SANITY
                int computed_len = s->end_idx - s->start_idx + 1;
                if (computed_len != st->seed_len_bases) {
                    fprintf(stderr, "[SANITY-FAIL] rid=%d start=%d end=%d expected=%d got=%d\n",
                            st->read_counter, s->start_idx, s->end_idx, st->seed_len_bases, computed_len);
                    exit(EXIT_FAILURE);
                }
#endif
                (*st->numberofSMEMs)++;
                }
            }

            st->pivot_base = next_pivot_after_seed_base(
                st->seed_end_base, st->seed_len_bases, emitted, pat);
            if (st->pivot_base < JT_LEN_NT_3STEP - 1) { st->pivot_base = -1; return 0; }
            if (st->pivot_base + 1 < min_seed_a)       { st->pivot_base = -1; return 0; }

            if (st->pivot_base >= JT_LEN_NT_3STEP - 1) {
                uint64_t next_addr = compute_jumpN_from_base4(pat, st->pivot_base, JT_LEN_NT_3STEP);
                if (jump_addr_is_valid(next_addr))
                    __builtin_prefetch(&jump_pointers[next_addr], 0, 1);
            }
            st->phase = 0;
            return 1;
        }

        st->phase = 1;
        RS3_PREFETCH_OCC(st->l, st->h, pat, st->read_idx_base);
        return 1;
    }

    if (st->phase == 1) {
        if (st->fm_loop_done) { st->phase = 2; return 1; }

        if (st->read_idx_base < 2) {
            st->fm_loop_done = 1; st->phase = 2; return 1;
        }

        uint64_t L_before = st->l, H_before = st->h;
        int idx_before = st->read_idx_base;

        int ok = fm_step3_b4(pat, &st->read_idx_base, &st->l, &st->h);

#ifdef TRY_FOUR_CASES_ON_FAIL
        if (!ok && idx_before > 0) {
            uint64_t bestL = L_before, bestH = H_before;
            int rescue = fm_rescue_left_b4(pat, idx_before,
                                           L_before, H_before, &bestL, &bestH);
            if (rescue) {
                st->l = bestL; st->h = bestH;
                st->read_idx_base = idx_before - 1;
                st->seed_len_bases += 1;
                st->fm_loop_done = 1; st->phase = 2; return 1;
            }
        }
#endif

        if (!ok) {
            st->l = L_before; st->h = H_before;
            st->read_idx_base = idx_before;
            st->fm_loop_done = 1; st->phase = 2; return 1;
        }

        st->seed_len_bases += BASES_PER_SYM;
        st->diff = st->h - st->l;

        if (st->diff == 1) {
            uint64_t ref_pos = reconstruct_ref_base_index(st->l);
            int mismatch_base = -1, new_read_idx = st->read_idx_base;
            uint64_t ref_after_tmp = ref_pos;
            st->leftmost_sym_tmp = ref_pos + 1;
            st->leftmost_off_tmp = 0;

            int matched = ref_walk_pairwise_back_b4(
                (uint8_t *)pat, st->read_idx_base, ref_pos,
                &mismatch_base, &ref_after_tmp, &new_read_idx,
                &st->leftmost_sym_tmp, &st->leftmost_off_tmp);
            st->seed_len_bases += matched;
            st->read_idx_base   = new_read_idx;
            st->ref_after       = ref_after_tmp;
            st->fm_loop_done = 1; st->phase = 2; return 1;
        }

        if (st->read_idx_base < 0) {
            st->fm_loop_done = 1; st->phase = 2; return 1;
        }

        RS3_PREFETCH_OCC(st->l, st->h, pat, st->read_idx_base);
        return 1;
    }

    if (st->phase == 2) {
        st->diff = st->h - st->l;
        if (st->diff == 1 && st->ref_after == RS_POS_UNSET) {
            uint64_t ref_pos = reconstruct_ref_base_index(st->l);
            st->ref_after = ref_pos;
            st->leftmost_sym_tmp = ref_pos + 1;
            st->leftmost_off_tmp = 0;
        }

        int emitted = 0;
        int interval = (int)st->diff;
        if (st->seed_len_bases >= min_seed_a && st->l < st->h
            && (phase1_cap == 0 || interval <= phase1_cap)) {
            emitted = 1;
            if (RS_SMEM_FULL(*st->numberofSMEMs)) {
                RS_SMEM_WARN_ONCE("Phase A");
            } else {
            SMEM *s = &st->matchArray[*st->numberofSMEMs];
            s->rid = st->read_counter;
            int start_idx = st->seed_end_base - (st->seed_len_bases - 1);
            if (start_idx < 0) start_idx = 0;
            int end_idx = st->seed_end_base;
            if (end_idx >= read_len_bases) end_idx = read_len_bases - 1;
            if (st->chosen_strand == 0) { s->start_idx = start_idx; s->end_idx = end_idx; }
            else {
                s->start_idx = (read_len_bases - 1) - end_idx;
                s->end_idx   = (read_len_bases - 1) - start_idx;
            }
            s->unique_flag = (st->diff == 1);
            s->unique_ref_pointer         = (st->diff == 1) ? (st->ref_after + 1) : 0;
            s->unique_leftmost_symbol_pos = (st->diff == 1) ? st->leftmost_sym_tmp : 0;
            s->unique_leftmost_base_off   = (st->diff == 1) ? st->leftmost_off_tmp : 0;
            s->low_ptr_read = st->l; s->low_ptr_rc_read = INT_MAX;
            s->smem_score = interval; s->seed_strand = (uint8_t)(st->chosen_strand);
#ifdef DEBUG_SANITY
            int computed_len = s->end_idx - s->start_idx + 1;
            if (computed_len != st->seed_len_bases) {
                fprintf(stderr, "[SANITY-FAIL] rid=%d start=%d end=%d expected=%d got=%d\n",
                        st->read_counter, s->start_idx, s->end_idx, st->seed_len_bases, computed_len);
                exit(EXIT_FAILURE);
            }
#endif
            (*st->numberofSMEMs)++;
            }
        } else {
            if (st->l < st->h && interval > 500
                && st->seed_len_bases >= min_seed_a) {
                int lo = st->seed_end_base - (st->seed_len_bases - 1);
                int hi = st->seed_end_base;
                if (lo < 0) lo = 0;
                if (hi >= st->read_len_bases) hi = st->read_len_bases - 1;
                for (int q = lo; q <= hi && q < RS_BATCH_MAX_READ_LEN; ++q)
                    st->rep_cov[q] = 1;
            }
        }

        st->pivot_base = next_pivot_after_seed_base(
            st->seed_end_base, st->seed_len_bases, emitted, pat);
        if (st->pivot_base < JT_LEN_NT_3STEP - 1) { st->pivot_base = -1; return 0; }
        if (st->pivot_base + 1 < min_seed_a)       { st->pivot_base = -1; return 0; }

        if (st->pivot_base >= JT_LEN_NT_3STEP - 1) {
            uint64_t next_addr = compute_jumpN_from_base4(pat, st->pivot_base, JT_LEN_NT_3STEP);
            if (jump_addr_is_valid(next_addr))
                __builtin_prefetch(&jump_pointers[next_addr], 0, 1);
        }
        st->phase = 0; st->fm_loop_done = 0; st->ref_after = RS_POS_UNSET;
        return 1;
    }

    return 0;
}

void phaseA3_batch_interleaved(
    const uint8_t **f4, const uint8_t **rc4,
    const int *read_lens, const int *read_ctrs,
    SMEM **matchArrays, uint64_t **nSMEMs,
    int *chosen_strands, int nreads)
{
    PhaseA3_PivotState slots[RS_BATCH];

    for (int s = 0; s < nreads; ++s) {
        phaseA3_slot_init(&slots[s], f4[s], rc4[s],
                          read_lens[s], read_ctrs[s],
                          matchArrays[s], nSMEMs[s]);
        chosen_strands[s] = slots[s].chosen_strand;
    }

    int active = nreads;
    int alive[RS_BATCH];
    for (int s = 0; s < nreads; ++s) alive[s] = 1;

    while (active > 0) {
        for (int s = 0; s < nreads; ++s) {
            if (!alive[s]) continue;
            if (!phaseA3_slot_step(&slots[s])) {
                alive[s] = 0; --active;
            }
        }
    }

    for (int s = 0; s < nreads; ++s)
        chosen_strands[s] = slots[s].chosen_strand;

    for (int s = 0; s < nreads; ++s) {
        int cov = 0;
        const int lim = slots[s].read_len_bases < RS_BATCH_MAX_READ_LEN
                      ? slots[s].read_len_bases : RS_BATCH_MAX_READ_LEN;
        for (int q = 0; q < lim; ++q) cov += slots[s].rep_cov[q];
        tl_rep_bases_3step[s] = (uint16_t)cov;
    }
    for (int s = nreads; s < RS_BATCH; ++s) tl_rep_bases_3step[s] = 0;
}
