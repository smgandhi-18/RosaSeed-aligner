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

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <time.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "profiling.h"
#include "macros.h"

uint64_t number_of_zero_mutation_mappings_found;
uint64_t number_of_unique_zero_mutation_mappings_found;
uint64_t number_of_unique_mappings_after_first_jump;
uint64_t counter_for_heap_access;
uint64_t phase2_counter;
uint64_t bwa_single_step_fn_access_count = 0;
uint64_t num_calls;
uint64_t counter_readunique_after1stjump;

void display_stats(){

    double pA = tprof[PHASE_A] * 1.0 / proc_freq;
    double pB = tprof[PHASE_B] * 1.0 / proc_freq;
    double s1 = tprof[SORT] * 1.0 / proc_freq;
    double sal = tprof[SAL] * 1.0 /proc_freq;
    double seed_total = pA + pB + s1;
    double seed_sal_total = pA + pB + s1 + sal;

    fprintf(stderr, "Time measured for phase A seeding : %0.6lf seconds.\n", tprof[PHASE_A]*1.0/proc_freq);
    fprintf(stderr, "Time measured for phase B/Gapfill seeding : %0.6lf seconds.\n", tprof[PHASE_B]*1.0/proc_freq);
    fprintf(stderr, "Time measured for sort : %0.6lf seconds.\n", tprof[SORT]*1.0/proc_freq);
    fprintf(stderr, "SAL time : %0.6lf seconds. \n", sal);
    fprintf(stderr, "Total seeding time (PhaseA + PhaseB + Sort) = %0.6lf\n", seed_total);
    fprintf(stderr, "Total seeding time (PhaseA + PhaseB + Sort + SAL) = %0.6lf\n", seed_sal_total);

}