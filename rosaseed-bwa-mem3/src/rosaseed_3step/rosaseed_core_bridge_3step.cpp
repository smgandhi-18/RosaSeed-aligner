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
#include "rosaseed_core_bridge_3step.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <atomic>

#include "rosaseed_3step/file_dec.h"
#include "rosaseed_3step/read_init.h"
#include "rosaseed_3step/load_data.h"
#include "rosaseed_3step/helper_functions.h"
#include "rosaseed_3step/macros.h"
#include "rosaseed_3step/seeding_kernel.h"
#include "rosaseed_3step/gap_fill_phase_3step.h"
#include "rosaseed_3step/phaseI_3step_slot_state.h"

static thread_local SMEM *tl_batch_matchArrays_3step[RS_BATCH];
static thread_local int   tl_batch_bufs_ready_3step = 0;

static void ensure_batch_match_arrays_3step(void)
{
    if (tl_batch_bufs_ready_3step) return;
    for (int s = 0; s < RS_BATCH; ++s) {
        tl_batch_matchArrays_3step[s] =
            (SMEM *)_mm_malloc(MATCH_ARRAY_CAPACITY * sizeof(SMEM), 64);
        if (!tl_batch_matchArrays_3step[s]) {
            fprintf(stderr,
                "[ERROR] RosaSeed 3-step batch matchArray[%d] alloc failed\n", s);
            exit(EXIT_FAILURE);
        }
    }
    tl_batch_bufs_ready_3step = 1;
}

static thread_local SMEM *tl_matchArray = NULL;
static thread_local int64_t *tl_rbeg_out = NULL;
static thread_local uint32_t *tl_seed_offsets = NULL;
static thread_local uint32_t *tl_seed_counts = NULL;
static thread_local int tl_buffers_initialized = 0;

static thread_local uint8_t *tl_loc_f4 = NULL;
static thread_local uint8_t *tl_loc_rc4 = NULL;
static thread_local int tl_read_buf_capacity = 0;

static thread_local int64_t tl_rbeg_capacity = 0;

static thread_local uint16_t *tl_rep_bases_out   = NULL;
static thread_local int64_t   tl_rep_bases_out_n = 0;

struct Rs3ThreadBufferGuard {
    bool armed = false;
    ~Rs3ThreadBufferGuard()
    {
        _mm_free(tl_matchArray);  tl_matchArray   = NULL;
        free(tl_seed_offsets);    tl_seed_offsets = NULL;
        free(tl_seed_counts);     tl_seed_counts  = NULL;
        free(tl_rbeg_out);        tl_rbeg_out     = NULL;  tl_rbeg_capacity = 0;
        free(tl_rep_bases_out);   tl_rep_bases_out = NULL; tl_rep_bases_out_n = 0;
        free(tl_loc_f4);          tl_loc_f4  = NULL;
        free(tl_loc_rc4);         tl_loc_rc4 = NULL;       tl_read_buf_capacity = 0;
        if (tl_batch_bufs_ready_3step) {
            for (int s = 0; s < RS_BATCH; ++s) {
                _mm_free(tl_batch_matchArrays_3step[s]);
                tl_batch_matchArrays_3step[s] = NULL;
            }
            tl_batch_bufs_ready_3step = 0;
        }
        tl_buffers_initialized = 0;
    }
};
static thread_local Rs3ThreadBufferGuard tl_buffer_guard_3step;
static inline void rs3_arm_thread_buffer_guard(void) { tl_buffer_guard_3step.armed = true; }

static void rosaseed_core_ensure_thread_buffers(int64_t max_hits_for_call, int32_t read_len)
{
    rs3_arm_thread_buffer_guard();
    if (!tl_matchArray) {
        tl_matchArray = (SMEM *)_mm_malloc(MATCH_ARRAY_CAPACITY * sizeof(SMEM), 64);
        tl_seed_offsets = (uint32_t *)malloc(MATCH_ARRAY_CAPACITY * sizeof(uint32_t));
        tl_seed_counts  = (uint32_t *)malloc(MATCH_ARRAY_CAPACITY * sizeof(uint32_t));
    }

    int64_t needed = MATCH_ARRAY_CAPACITY * g_sa_max_occ;

    if (tl_rbeg_capacity < needed) {
        int64_t *newbuf = (int64_t *)realloc(tl_rbeg_out, needed * sizeof(int64_t));
        if (!newbuf) {
            fprintf(stderr, "[ERROR] failed to allocate tl_rbeg_out\n");
            exit(EXIT_FAILURE);
        }
        tl_rbeg_out = newbuf;
        tl_rbeg_capacity = needed;
    }

    if (!tl_matchArray || !tl_seed_offsets || !tl_seed_counts || !tl_rbeg_out) {
        fprintf(stderr, "[ERROR] RosaSeed thread-local buffer allocation failed\n");
        exit(EXIT_FAILURE);
    }

    if (tl_read_buf_capacity < read_len) {
        uint8_t *new_f4 = (uint8_t *)realloc(tl_loc_f4, read_len * sizeof(uint8_t));
        uint8_t *new_rc4 = (uint8_t *)realloc(tl_loc_rc4, read_len * sizeof(uint8_t));

        if (!new_f4 || !new_rc4) {
            fprintf(stderr, "[ERROR] failed to allocate read buffers\n");
            exit(EXIT_FAILURE);
        }

        tl_loc_f4 = new_f4;
        tl_loc_rc4 = new_rc4;
        tl_read_buf_capacity = read_len;
    }
}

const char *REFERENCE_GENOME_FILE = NULL;
const char *C_VEC_FILE            = NULL;
const char *JUMP_TABLE_FILE       = NULL;
const char *READS_FILE            = NULL;
int         NUM_OF_READS_IN_FILE  = 2147483647;

const char *SA_LS_WORD_BIN_FILE   = NULL;
const char *SA_MSB_BIT_BIN_FILE   = NULL;
const char *OCC_BIN_FILE          = NULL;

static std::atomic<uint64_t> rs_t_phase1{0};
static std::atomic<uint64_t> rs_t_phase2_or_gapfill{0};
static std::atomic<uint64_t> rs_t_sort{0};
static std::atomic<uint64_t> rs_t_sal{0};
static std::atomic<uint64_t> rs_t_total_core{0};

int g_min_seed_len_A  = 19;
int g_min_seed_len_BC = 20;
int g_min_intv        = 20;
int g_phase1_cap      = 5000;
int g_gap_threshold   = 5;
int g_num_pivots_B    = 3;
int g_gap_left_step   = 4;
int g_sa_max_occ      = 500;
int g_is_fastq = 0;

static int g_rosaseed_core_initialized = 0;
static ThreeStepMapInfo g_rosaseed_mapinfo;

static char path_ref16_bin[1024];
static char path_cvec[1024];
static char path_jt[1024];
static char path_sa_bin[1024];
static char path_msb_bin[1024];
static char path_occ_bin[1024];

static inline uint8_t rosaseed_to_b4(unsigned char c)
{
    if (c <= 3) return c;
    if (c == 4) return 4;

    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default:            return 4;
    }
}

static void rosaseed_seq_to_b4_arrays(const char *seq,
                                      int read_len,
                                      uint8_t *fwd,
                                      uint8_t *rc)
{
    for (int i = 0; i < read_len; ++i) {
        fwd[i] = rosaseed_to_b4((unsigned char)seq[i]);
    }

    for (int i = 0; i < read_len; ++i) {
        uint8_t f = fwd[read_len - 1 - i];
        rc[i] = (f == 4) ? 4 : (uint8_t)(f ^ 0x3u);
    }
}

#ifdef DEBUG_RS3_SEQCHECK

static inline uint8_t rs3_ref_sym_base(uint8_t sym, uint8_t off)
{
    if (off == 0) return (sym >> 4) & 0x3;
    if (off == 1) return (sym >> 2) & 0x3;
    return sym & 0x3;
}

static inline int rs3_ref_base_at_bwa_coord(
    const ThreeStepMapInfo *info,
    uint64_t bwa_pos,
    uint8_t *out_base)
{
    if (!info || !out_base) return 0;
    if (bwa_pos >= 2ULL * info->L) return 0;

    uint64_t x = bwa_pos;
    uint64_t sym_pos = UINT64_MAX;
    uint8_t off = 0;

    if (x < info->L) {
        off = (uint8_t)(x % 3);
        uint64_t local = x / 3;

        if (off == 0) {
            if (local >= info->n0) return 0;
            sym_pos = info->off_f0 + local;
        } else if (off == 1) {
            if (local >= info->n1) return 0;
            sym_pos = info->off_f1 + local;
        } else {
            if (local >= info->n2) return 0;
            sym_pos = info->off_f2 + local;
        }
    } else {
        x -= info->L;

        off = (uint8_t)(x % 3);
        uint64_t local = x / 3;

        if (off == 0) {
            if (local >= info->n0) return 0;
            sym_pos = info->off_rc0 + local;
        } else if (off == 1) {
            if (local >= info->n1) return 0;
            sym_pos = info->off_rc1 + local;
        } else {
            if (local >= info->n2) return 0;
            sym_pos = info->off_rc2 + local;
        }
    }

    if (sym_pos >= info->total_derived) return 0;

    uint8_t sym = REF_AT(sym_pos);
    *out_base = rs3_ref_sym_base(sym, off);

    return 1;
}

static int rs3_seed_check_ref(
    const ThreeStepMapInfo *info,
    const uint8_t *read_f4,
    int qbeg,
    int len,
    uint64_t rbeg,
    int *first_bad_j,
    uint8_t *read_base,
    uint8_t *ref_base)
{
    if (first_bad_j) *first_bad_j = -1;
    if (read_base) *read_base = 255;
    if (ref_base) *ref_base = 255;

    for (int j = 0; j < len; ++j) {
        uint8_t rb = 255;

        if (!rs3_ref_base_at_bwa_coord(info, rbeg + (uint64_t)j, &rb)) {
            return 2;
        }

        uint8_t qb = read_f4[qbeg + j];

        if (rb != qb) {
            if (first_bad_j) *first_bad_j = j;
            if (read_base) *read_base = qb;
            if (ref_base) *ref_base = rb;
            return 0;
        }
    }

    return 1;
}

static int rs3_seed_matches_ref(
    const ThreeStepMapInfo *info,
    const uint8_t *read_f4,
    int qbeg,
    int len,
    uint64_t rbeg)
{
    int j;
    uint8_t qb, rb;
    return rs3_seed_check_ref(info, read_f4, qbeg, len, rbeg, &j, &qb, &rb) == 1;
}

#endif

int64_t rosaseed_core_seed_one_read_3step(
    const char *seq,
    int read_len,
    int rid,
    rosaseed_core_hit_t *hits,
    int64_t max_hits)
{

    if (!g_rosaseed_core_initialized) {
        fprintf(stderr, "[ERROR] RosaSeed core not initialized before Phase I\n");
        return -1;
    }

    if (read_len <= 0) return -1;

    rosaseed_core_ensure_thread_buffers(max_hits, read_len);

    SMEM *matchArray = tl_matchArray;
    int64_t *rbeg_out = tl_rbeg_out;
    uint32_t *seed_offsets = tl_seed_offsets;
    uint32_t *seed_counts = tl_seed_counts;

    uint8_t *loc_f4 = tl_loc_f4;
    uint8_t *loc_rc4 = tl_loc_rc4;

    rosaseed_seq_to_b4_arrays(seq, read_len, loc_f4, loc_rc4);

    uint64_t numberofSMEMs = 0;
    int chosen_strand = 0;
    int read_ctr = rid;

    uint64_t smems_before_gapfill = numberofSMEMs;

    uint64_t t0 = __rdtsc();
    phaseA_3step(matchArray,
                   &numberofSMEMs,
                   &read_ctr,
                   loc_f4,
                   loc_rc4,
                   &chosen_strand,
                   read_len);
    rs_t_phase1.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);

    uint64_t totalsmems = numberofSMEMs;
    uint64_t smems_before = totalsmems;

    #ifdef ENABLE_PHASE_II

    #  ifdef ENABLE_F_RC_CHOICE
        if (chosen_strand == 0) {
            t0 = __rdtsc();
            phaseB_3step(loc_f4,
                            matchArray,
                            &totalsmems,
                            &read_ctr,
                            &g_min_intv,
                            &chosen_strand,
                            read_len);
            rs_t_phase2_or_gapfill.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
        } else {
            t0 = __rdtsc();
            phaseB_3step(loc_rc4,
                            matchArray,
                            &totalsmems,
                            &read_ctr,
                            &g_min_intv,
                            &chosen_strand,
                            read_len);
            rs_t_phase2_or_gapfill.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
        }
    #  else
        t0 = __rdtsc();
        phaseB_3step(loc_f4,
                        matchArray,
                        &totalsmems,
                        &read_ctr,
                        &g_min_intv,
                        &chosen_strand,
                        read_len);
        rs_t_phase2_or_gapfill.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
    #  endif

        if (totalsmems > 0) {
            t0 = __rdtsc();
            sort_smems_for_read(matchArray, totalsmems);
            rs_t_sort.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
        }

    #else

        if (totalsmems > 0) {
            t0 = __rdtsc();
            sort_smems_for_read(matchArray, totalsmems);
            rs_t_sort.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
        }

        smems_before = totalsmems;

        t0 = __rdtsc();
        gap_fill_phase_3step(loc_f4,
                        loc_rc4,
                        matchArray,
                        &totalsmems,
                        (uint64_t)MATCH_ARRAY_CAPACITY,
                        read_ctr,
                        g_min_intv,
                        chosen_strand,
                        read_len);
        rs_t_phase2_or_gapfill.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);

        if (totalsmems > smems_before) {
            t0 = __rdtsc();
            sort_smems_for_read(matchArray, totalsmems);
            rs_t_sort.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);
        }

    #endif

#ifdef DEBUG_ROSASEED_INPROCESS_MODE
    #  ifdef ENABLE_PHASE_II
        fprintf(stderr,
                "[RS_MODE] rid=%d mode=PhaseI+PhaseII phaseI=%lu final=%lu added=%lu\n",
                rid,
                (unsigned long)numberofSMEMs,
                (unsigned long)totalsmems,
                (unsigned long)(totalsmems - numberofSMEMs));
    #  else
        fprintf(stderr,
                "[RS_MODE] rid=%d mode=PhaseI+GapFill phaseI=%lu final=%lu added=%lu\n",
                rid,
                (unsigned long)numberofSMEMs,
                (unsigned long)totalsmems,
                (unsigned long)(totalsmems - numberofSMEMs));
    #  endif
#endif

    memset(seed_offsets, 0, MATCH_ARRAY_CAPACITY * sizeof(uint32_t));
    memset(seed_counts, 0, MATCH_ARRAY_CAPACITY * sizeof(uint32_t));

    t0 = __rdtsc();
    materialize_read_rbegs_3step(
        &g_rosaseed_mapinfo,
        matchArray,
        totalsmems,
        g_sa_max_occ,
        rbeg_out,
        seed_offsets,
        seed_counts
    );
    rs_t_sal.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);

#ifdef DEBUG_RS3_MAT_BRIDGE
    {
        uint32_t total_hits_dbg = 0;
        for (uint64_t ii = 0; ii < totalsmems; ++ii) {
            total_hits_dbg += seed_counts[ii];
        }

        fprintf(stderr,
            "[INT_MAT_READ] rid=%d seeds=%llu total_hits=%u read_len=%d\n",
            rid,
            (unsigned long long)totalsmems,
            total_hits_dbg,
            read_len);

        for (uint64_t si = 0; si < totalsmems && si < 20; ++si) {
            const SMEM *s = &matchArray[si];
            int len_dbg = s->end_idx - s->start_idx + 1;

            fprintf(stderr,
                "[INT_MAT_SEED] rid=%d seed=%llu qbeg=%d qend=%d len=%d "
                "strand=%u unique=%d low=%llu width=%d "
                "leftsym=%llu off=%u offset=%u count=%u\n",
                rid,
                (unsigned long long)si,
                s->start_idx,
                s->end_idx,
                len_dbg,
                s->seed_strand,
                s->unique_flag,
                (unsigned long long)s->low_ptr_read,
                s->smem_score,
                (unsigned long long)s->unique_leftmost_symbol_pos,
                (unsigned)s->unique_leftmost_base_off,
                seed_offsets[si],
                seed_counts[si]);

            for (uint32_t h = 0; h < seed_counts[si] && h < 20; ++h) {
                int64_t rbeg_dbg = rbeg_out[seed_offsets[si] + h];

                fprintf(stderr,
                    "[INT_MAT_HIT] rid=%d seed=%llu hit=%u qbeg=%d len=%d rbeg=%lld\n",
                    rid,
                    (unsigned long long)si,
                    h,
                    s->start_idx,
                    len_dbg,
                    (long long)rbeg_dbg);
            }
        }
    }
#endif

    int64_t out_count = 0;

    for (uint64_t i = 0; i < totalsmems; ++i) {
        int qbeg = matchArray[i].start_idx;
        int len  = matchArray[i].end_idx - matchArray[i].start_idx + 1;

        for (uint32_t h = 0; h < seed_counts[i]; ++h) {
            if (out_count >= max_hits) {
                return -1;
            }

            int64_t rbeg = rbeg_out[seed_offsets[i] + h];

            if (qbeg < 0 || len <= 0 || qbeg + len > read_len ||
                rbeg < 0 || (uint64_t)rbeg + (uint64_t)len > 2ULL * rosaseed_L) {

                continue;
            }

            #ifdef DEBUG_RS3_SEQCHECK
            static std::atomic<uint64_t> bad_prints{0};
            static std::atomic<uint64_t> uncheckable_prints{0};

            int bad_j = -1;
            uint8_t qb = 255, rb = 255;

            int chk = rs3_seed_check_ref(&g_rosaseed_mapinfo,
                                         loc_f4,
                                         qbeg,
                                         len,
                                         (uint64_t)rbeg,
                                         &bad_j,
                                         &qb,
                                         &rb);

            if (chk == 0) {
                uint64_t n = bad_prints.fetch_add(1);

                if (n < 200) {
                    fprintf(stderr,
                        "[RS3_BAD_MAT] rid=%d seed_i=%lu h=%u "
                        "qbeg=%d len=%d strand=%d rbeg=%lld bad_j=%d "
                        "read_base=%u ref_base=%u "
                        "low=%llu width=%d unique=%d leftsym=%llu off=%u\n",
                        rid,
                        (unsigned long)i,
                        h,
                        qbeg,
                        len,
                        matchArray[i].seed_strand,
                        (long long)rbeg,
                        bad_j,
                        (unsigned)qb,
                        (unsigned)rb,
                        (unsigned long long)matchArray[i].low_ptr_read,
                        matchArray[i].smem_score,
                        matchArray[i].unique_flag,
                        (unsigned long long)matchArray[i].unique_leftmost_symbol_pos,
                        (unsigned)matchArray[i].unique_leftmost_base_off);

                    fprintf(stderr,
                        "[RS3_SHIFT_TEST] same=%d minus1=%d plus1=%d minus3=%d plus3=%d\n",
                        rs3_seed_matches_ref(&g_rosaseed_mapinfo, loc_f4, qbeg, len, (uint64_t)rbeg),
                        (rbeg > 0) ? rs3_seed_matches_ref(&g_rosaseed_mapinfo, loc_f4, qbeg, len, (uint64_t)(rbeg - 1)) : 0,
                        rs3_seed_matches_ref(&g_rosaseed_mapinfo, loc_f4, qbeg, len, (uint64_t)(rbeg + 1)),
                        (rbeg >= 3) ? rs3_seed_matches_ref(&g_rosaseed_mapinfo, loc_f4, qbeg, len, (uint64_t)(rbeg - 3)) : 0,
                        rs3_seed_matches_ref(&g_rosaseed_mapinfo, loc_f4, qbeg, len, (uint64_t)(rbeg + 3)));
                }
            } else if (chk == 2) {
                uint64_t n = uncheckable_prints.fetch_add(1);

                if (n < 20) {
                    fprintf(stderr,
                        "[RS3_UNCHECKABLE] rid=%d seed_i=%lu h=%u "
                        "qbeg=%d len=%d strand=%d rbeg=%lld "
                        "low=%llu width=%d unique=%d leftsym=%llu off=%u\n",
                        rid,
                        (unsigned long)i,
                        h,
                        qbeg,
                        len,
                        matchArray[i].seed_strand,
                        (long long)rbeg,
                        (unsigned long long)matchArray[i].low_ptr_read,
                        matchArray[i].smem_score,
                        matchArray[i].unique_flag,
                        (unsigned long long)matchArray[i].unique_leftmost_symbol_pos,
                        (unsigned)matchArray[i].unique_leftmost_base_off);
                }
            }
            #endif

            hits[out_count].qbeg = qbeg;
            hits[out_count].len  = len;
            hits[out_count].rbeg = rbeg;
            hits[out_count].occ = seed_counts[i];
            out_count++;
        }
    }

    return out_count;
}

#if defined(LOAD_JTABLE_14nt) || defined(LOAD_JTABLE_16nt)
#  error "3-step supports only LOAD_JTABLE_15nt: 15 nt is 5 symbols of 3 bases, \
whereas 14 and 16 nt are not whole numbers of symbols."
#endif

int rosaseed_core_init_3step(const rosaseed_core_config_t *cfg)
{
    if (g_rosaseed_core_initialized) return 0;

    if (cfg == NULL || cfg->index_dir == NULL) {
        fprintf(stderr, "[ERROR] RosaSeed core init requires index_dir\n");
        return -1;
    }

    g_min_seed_len_A  = cfg->min_seed_len_A;
    g_min_seed_len_BC = cfg->min_seed_len_BC;
    g_min_intv        = cfg->min_intv;
    g_phase1_cap      = cfg->phase1_cap;
    g_gap_threshold   = cfg->gap_threshold;
    g_num_pivots_B    = cfg->num_pivots_B;
    g_gap_left_step   = cfg->gap_left_step;
    g_sa_max_occ      = (int)cfg->sa_max_occ;

    snprintf(path_ref16_bin, sizeof(path_ref16_bin),
            "%s/ref64_packed.bin",
            cfg->index_dir);

    snprintf(path_cvec, sizeof(path_cvec),
             "%s/c_vector.txt",
             cfg->index_dir);

    int cf = 1 << SA_COMPRESSION_FACTOR_POWER;

    snprintf(path_sa_bin, sizeof(path_sa_bin),
             "%s/sa_ls_word_cf%d.bin",
             cfg->index_dir, cf);

    snprintf(path_msb_bin, sizeof(path_msb_bin),
             "%s/sa_ms_byte_cf%d.bin",
             cfg->index_dir, cf);

    snprintf(path_occ_bin, sizeof(path_occ_bin),
             "%s/cp_occ_full_3step.bin",
             cfg->index_dir);

    snprintf(path_jt, sizeof(path_jt),
             "%s/jumptable_15nt.bin",
             cfg->index_dir);

    REFERENCE_GENOME_FILE = path_ref16_bin;
    C_VEC_FILE            = path_cvec;
    JUMP_TABLE_FILE       = path_jt;
    SA_LS_WORD_BIN_FILE   = path_sa_bin;
    SA_MSB_BIT_BIN_FILE   = path_msb_bin;
    OCC_BIN_FILE          = path_occ_bin;

    fprintf(stderr, "[INFO] RosaSeed variant: 3-step (radix-64, 3 bases per symbol)\n");
    fprintf(stderr, "[INFO] RosaSeed core init\n");
    fprintf(stderr, "[INFO] RosaSeed index dir: %s\n", cfg->index_dir);

    fprintf(stderr,
        "[RS_DEBUG] SA_COMPRESSION_FACTOR_POWER=%d CF=%d\n",
        SA_COMPRESSION_FACTOR_POWER,
        1 << SA_COMPRESSION_FACTOR_POWER);

    rosaseed_3step_read_index_metadata();
    allocate_memory();
    load_bwt_data_structures();
    init_three_step_mapinfo(&g_rosaseed_mapinfo, rosaseed_L);

    g_rosaseed_core_initialized = 1;

    fprintf(stderr, "Phase 1 cap : %d\n", g_phase1_cap);
    fprintf(stderr, "[INFO] RosaSeed core index loaded successfully\n");
    return 0;
}

void rosaseed_core_destroy(void)
{
    if (!g_rosaseed_core_initialized) return;

    if (tl_batch_bufs_ready_3step) {
        for (int s = 0; s < RS_BATCH; ++s) {
            if (tl_batch_matchArrays_3step[s]) {
                _mm_free(tl_batch_matchArrays_3step[s]);
                tl_batch_matchArrays_3step[s] = NULL;
            }
        }
        tl_batch_bufs_ready_3step = 0;
    }

    free_memory();
    g_rosaseed_core_initialized = 0;
}

extern "C" int rosaseed_core_rep_bases(int64_t i)
{
    if (!tl_rep_bases_out || i < 0 || i >= tl_rep_bases_out_n) return 0;
    return (int)tl_rep_bases_out[i];
}

int64_t rosaseed_core_seed_batch_interleaved_3step(
    const char **seqs,
    const int   *read_lens,
    const int   *rids,
    int          nreads,
    rosaseed_core_hit_t *hits,
    int64_t      max_hits,
    int64_t     *hit_offsets)
{
    if (!g_rosaseed_core_initialized) {
        fprintf(stderr, "[ERROR] RosaSeed 3-step core not initialized\n");
        return -1;
    }
    if (nreads <= 0) return 0;

    rs3_arm_thread_buffer_guard();
    ensure_batch_match_arrays_3step();

    if (tl_rep_bases_out_n < nreads) {
        uint16_t *nb = (uint16_t *)realloc(tl_rep_bases_out, (size_t)nreads * sizeof(uint16_t));
        if (!nb) {
            fprintf(stderr, "[ERROR] RosaSeed 3-step: rep_bases alloc failed for %d reads\n", nreads);
            return -1;
        }
        tl_rep_bases_out   = nb;
        tl_rep_bases_out_n = nreads;
    }
    memset(tl_rep_bases_out, 0, (size_t)nreads * sizeof(uint16_t));

    int max_rlen = 0;
    for (int i = 0; i < nreads; ++i)
        if (read_lens[i] > max_rlen) max_rlen = read_lens[i];

    if (max_rlen > RS_BATCH_MAX_READ_LEN) {
        fprintf(stderr,
            "[ERROR] read_len=%d exceeds RS_BATCH_MAX_READ_LEN=%d; "
            "rebuild with larger RS_BATCH_MAX_READ_LEN\n",
            max_rlen, RS_BATCH_MAX_READ_LEN);
        return -1;
    }

    rosaseed_core_ensure_thread_buffers(max_hits, max_rlen);

    int64_t  *rbeg_out     = tl_rbeg_out;
    uint32_t *seed_offsets = tl_seed_offsets;
    uint32_t *seed_counts  = tl_seed_counts;

    uint8_t f4_bufs [RS_BATCH][RS_BATCH_MAX_READ_LEN];
    uint8_t rc4_bufs[RS_BATCH][RS_BATCH_MAX_READ_LEN];

    int64_t total_hits_out = 0;
    int     base           = 0;

    while (base < nreads) {
        int batch_n = nreads - base;
        if (batch_n > RS_BATCH) batch_n = RS_BATCH;

        const uint8_t *f4_ptrs [RS_BATCH];
        const uint8_t *rc4_ptrs[RS_BATCH];
        int             rlens_b [RS_BATCH];
        int             rctrs_b [RS_BATCH];
        SMEM           *ma_ptrs [RS_BATCH];
        uint64_t        nsmems_b[RS_BATCH];
        uint64_t       *nsmems_ptrs[RS_BATCH];
        int             chosen_strands[RS_BATCH];

        for (int s = 0; s < batch_n; ++s) {
            int idx  = base + s;
            int rlen = read_lens[idx];
            rosaseed_seq_to_b4_arrays(seqs[idx], rlen, f4_bufs[s], rc4_bufs[s]);
            f4_ptrs [s]    = f4_bufs[s];
            rc4_ptrs[s]    = rc4_bufs[s];
            rlens_b [s]    = rlen;
            rctrs_b [s]    = rids[idx];
            ma_ptrs [s]    = tl_batch_matchArrays_3step[s];
            nsmems_b[s]    = 0;
            nsmems_ptrs[s] = &nsmems_b[s];
            chosen_strands[s] = 0;
        }

        uint64_t t0 = __rdtsc();
        phaseA3_batch_interleaved(
            f4_ptrs, rc4_ptrs,
            rlens_b, rctrs_b,
            ma_ptrs, nsmems_ptrs,
            chosen_strands, batch_n);
        rs_t_phase1.fetch_add(__rdtsc() - t0, std::memory_order_relaxed);

        {
            const uint16_t *rb = phaseA3_last_rep_bases();
            for (int s = 0; s < batch_n; ++s) {
                int64_t li = (int64_t)base + s;
                if (tl_rep_bases_out && li < tl_rep_bases_out_n)
                    tl_rep_bases_out[li] = rb[s];
            }
        }

        for (int s = 0; s < batch_n; ++s) {
            int     idx    = base + s;
            int     rlen   = read_lens[idx];
            int     rid    = rids[idx];
            SMEM   *ma     = tl_batch_matchArrays_3step[s];
            uint64_t numberofSMEMs = nsmems_b[s];
            int      chosen_strand = chosen_strands[s];
            int      read_ctr = rid;

            uint64_t totalsmems  = numberofSMEMs;
            uint64_t smems_before = totalsmems;
            uint8_t *lf4  = f4_bufs[s];
            uint8_t *lrc4 = rc4_bufs[s];

#ifdef ENABLE_PHASE_II
            {
                const int pf_dist = 3;
                for (int ahead = 1; ahead <= pf_dist && s + ahead < batch_n; ++ahead) {
                    const uint8_t *pf_pat =
                        (chosen_strands[s + ahead] == 0)
                        ? f4_bufs[s + ahead]
                        : rc4_bufs[s + ahead];
                    int pf_rlen = read_lens[base + s + ahead];

                    int pf_pivot = pf_rlen - 1;

                    if (pf_pivot >= JT_LEN_NT_3STEP - 1) {
                        uint64_t pf_addr = 0;
                        int pf_valid = 1;
                        for (int k = 0; k < JT_LEN_NT_3STEP; ++k) {
                            uint8_t nt = pf_pat[pf_pivot - k];
                            if (nt >= 4) { pf_valid = 0; break; }
                            pf_addr |= ((uint64_t)nt) << (2 * k);
                        }

                        if (pf_valid) {
                            uint64_t pf_jp = jump_pointers[pf_addr];
                            uint64_t pf_l = 0, pf_h = 0, pf_diff = 0;
                            extract_jump_bounds(pf_jp, &pf_l, &pf_h, &pf_diff);

                            if (pf_l < pf_h) {
                                RS3_PREFETCH_OCC(pf_l, pf_h, pf_pat, pf_pivot - JT_LEN_NT_3STEP);
                            }
                        }
                    }
                }
            }

#  ifdef ENABLE_F_RC_CHOICE
            if (chosen_strand == 0) {
                t0 = __rdtsc();
                phaseB_3step(lf4, ma, &totalsmems,
                             &read_ctr, &g_min_intv, &chosen_strand, rlen);
                rs_t_phase2_or_gapfill.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            } else {
                t0 = __rdtsc();
                phaseB_3step(lrc4, ma, &totalsmems,
                             &read_ctr, &g_min_intv, &chosen_strand, rlen);
                rs_t_phase2_or_gapfill.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            }
#  else
            t0 = __rdtsc();
            phaseB_3step(lf4, ma, &totalsmems,
                         &read_ctr, &g_min_intv, &chosen_strand, rlen);
            rs_t_phase2_or_gapfill.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
#  endif
            if (totalsmems > 0) {
                t0 = __rdtsc();
                sort_smems_for_read(ma, totalsmems);
                rs_t_sort.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            }
#else
            if (totalsmems > 0) {
                t0 = __rdtsc();
                sort_smems_for_read(ma, totalsmems);
                rs_t_sort.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            }
            smems_before = totalsmems;
            t0 = __rdtsc();
            gap_fill_phase_3step(lf4, lrc4, ma, &totalsmems,
                                 (uint64_t)MATCH_ARRAY_CAPACITY,
                                 read_ctr, g_min_intv, chosen_strand, rlen);
            rs_t_phase2_or_gapfill.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            if (totalsmems > smems_before) {
                t0 = __rdtsc();
                sort_smems_for_read(ma, totalsmems);
                rs_t_sort.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);
            }
#endif

            if (hit_offsets) hit_offsets[idx] = total_hits_out;

            memset(seed_offsets, 0, totalsmems * sizeof(uint32_t));
            memset(seed_counts,  0, totalsmems * sizeof(uint32_t));

            t0 = __rdtsc();
            materialize_read_rbegs_3step(
                &g_rosaseed_mapinfo, ma, totalsmems,
                g_sa_max_occ, rbeg_out, seed_offsets, seed_counts);
            rs_t_sal.fetch_add(__rdtsc()-t0, std::memory_order_relaxed);

            for (uint64_t i = 0; i < totalsmems; ++i) {
                int qbeg = ma[i].start_idx;
                int len  = ma[i].end_idx - ma[i].start_idx + 1;
                for (uint32_t h = 0; h < seed_counts[i]; ++h) {
                    if (total_hits_out >= max_hits) return -1;
                    int64_t rbeg = rbeg_out[seed_offsets[i] + h];
                    if (qbeg < 0 || len <= 0 || qbeg + len > rlen ||
                        rbeg < 0 || (uint64_t)rbeg + (uint64_t)len > 2ULL * rosaseed_L)
                        continue;
                    hits[total_hits_out].qbeg = qbeg;
                    hits[total_hits_out].len  = len;
                    hits[total_hits_out].rbeg = rbeg;
                    hits[total_hits_out].occ  = seed_counts[i];
                    total_hits_out++;
                }
            }
        }
        base += batch_n;
    }
    return total_hits_out;
}

void rosaseed_core_print_timing(double proc_freq)
{
    fprintf(stderr, "Phase I        : %.3f sec\n",
        rs_t_phase1.load(std::memory_order_relaxed) / proc_freq);

    fprintf(stderr, "PhaseII/GapFill: %.3f sec\n",
            rs_t_phase2_or_gapfill.load(std::memory_order_relaxed) / proc_freq);

    fprintf(stderr, "Sort           : %.3f sec\n",
            rs_t_sort.load(std::memory_order_relaxed) / proc_freq);

    fprintf(stderr, "SAL/materialize: %.3f sec\n",
            rs_t_sal.load(std::memory_order_relaxed) / proc_freq);
}
