/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3 and the primer3 suite.

    Primer3 and the primer3 suite are free software;
    you can redistribute them and/or modify them under the terms
    of the GNU General Public License as published by the Free
    Software Foundation; either version 2 of the License, or (at
    your option) any later version.

    This software is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file (file gpl-2.0.txt in the source
    distribution); if not, write to the Free Software
    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/

#include <string.h> /* strcpy */
#include "print_boulder.h"

#include "p3_exit_codes.h"
static const char *pr_program_name = "Program name is probably primer3_core";

/* Where the output_...() functions send the tags */
typedef struct output_target {
  p3_output_fn fn;
  void *ctx;
  int   status;  /* First value other than 0 that fn returned; after it,
                    nothing more is sent */
} output_target;

static void   output_string(output_target *out, const char *tag_start,
                            const char *suffix, const char *tag_end,
                            const char *string);
static void   output_int(output_target *out, const char *tag_start,
                         const char *suffix, const char *tag_end,
                         int value);
static void   output_int_pair(output_target *out, const char *tag_start,
                              const char *suffix, const char *tag_end,
                              int value1, int value2);
static void   output_double(output_target *out, const char *tag_start,
                            const char *suffix, const char *tag_end,
                            double number, int precision);
static void   output_double_string(output_target *out, const char *tag_start,
                                   const char *suffix, const char *tag_end,
                                   double number, int precision,
                                   const char *string);
static void   output_all_explain(output_target *,
                                 const p3_global_settings *,
                                 const seq_args *,
                                 const p3retval *);
static int    print_tag(void *ctx, const char *tag,
                        const p3_output_value *value);
static int    flush_stdout(void);

/* See comments in print_boulder.h */
int
p3_output_record(const p3_global_settings *pa,
                 const seq_args *sa,
                 const p3retval *retval,
                 int   explain_flag,
                 p3_output_fn output,
                 void *ctx) {
  output_target target;
  output_target *out = &target;

  /* The pointers to warning tag */
  char *warning;

  /* A place to put a string containing all error messages */
  pr_append_str *combined_retval_err = NULL;

  /* A small spacer; WARNING this is a fixed size
     buffer, but plenty bigger than
     log(2^64, 10), the longest character
     string that is needed for a 64 bit integer. */
  char suffix [100];

  /* Pointers for the primer set just printing */
  primer_rec *fwd, *rev, *intl;
 
  /* Variables only used for Primer Lists */
  int num_fwd, num_rev, num_int, num_pair, num_print;
  int print_fwd = 0;
  int print_rev = 0;
  int print_int = 0;
    
  /* Switches for printing this primer */
  int go_fwd = 0;
  int go_rev = 0;
  int go_int = 0;
    
  /* The number of loop cycles */
  int loop_max;
    
  /* That links to the included region */
  int i, incl_s = sa->incl_s;
  /* SEQUENCE_FIRST_BASE_INDEX or PRIMER_FIRST_BASE_INDEX */
  int first_base_index = p3_get_first_base_index(pa, sa);
    
  /* Check: are all pointers linked to something*/
  PR_ASSERT(NULL != pa);
  PR_ASSERT(NULL != sa);
  PR_ASSERT(NULL != retval);
  PR_ASSERT(NULL != output);

  target.fn = output;
  target.ctx = ctx;
  target.status = 0;
        
  /* Check if there are warnings and print them */
  if ((warning = p3_get_rv_and_gs_warnings(retval, pa)) != NULL) { 
    output_string(out, "PRIMER_WARNING", "", "", warning);
    free(warning);
    if (0 != target.status) {
      return target.status;
    }
  }

  combined_retval_err = create_pr_append_str();
  if (NULL == combined_retval_err) {
    return P3_OUTPUT_OUT_OF_MEMORY;
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->glob_err.data)) {
    destroy_pr_append_str(combined_retval_err);
    return P3_OUTPUT_OUT_OF_MEMORY;
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->per_sequence_err.data)) {
    destroy_pr_append_str(combined_retval_err);
    return P3_OUTPUT_OUT_OF_MEMORY;
  }

  /* Check if there are errors, print and return */
  if (!pr_is_empty(combined_retval_err)) {
    output_string(out, "PRIMER_ERROR", "", "",
                  pr_append_str_chars(combined_retval_err));
    destroy_pr_append_str(combined_retval_err);
    return target.status;
  }
  destroy_pr_append_str(combined_retval_err);

  /* Get how many primers are in the array */
  num_fwd = retval->fwd.num_elem;
  num_rev = retval->rev.num_elem;
  num_int = retval->intl.num_elem;
  num_pair = retval->best_pairs.num_pairs;

  /* Prints out statistics about the primers */
  if (explain_flag) {
    output_all_explain(out, pa, sa, retval);
  }
    
  /* Print out the stop codon if a reading frame was specified */
  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    int stop = retval->stop_codon_pos;
    if (stop != -1) {
      stop += first_base_index;
    } else if (first_base_index < 0) {
      stop = PR_NULL_START_CODON_POS;   /* -1000000: below every position */
    }
    output_int(out, "PRIMER_STOP_CODON_POSITION", "", "", stop);
  }
    
  /* How often has the loop to be done? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how may primers should be printed */
    num_print = pa->num_return;
    /* Set how many primers will be printed */
    print_fwd = (num_print < num_fwd) ? num_print : num_fwd;
    print_rev = (num_print < num_rev) ? num_print : num_rev;
    print_int = (num_print < num_int) ? num_print : num_int;
    /* Get which list has to print most primers */
    loop_max = 0;
    if (loop_max < print_fwd) {
      loop_max = print_fwd;
    }
    if (loop_max < print_rev) {
      loop_max = print_rev;
    }
    if (loop_max < print_int) {
      loop_max = print_int;
    }
    /* Now the vars are there how often we have to go
     * through the loop and how many of each primer can
     * be printed. */
    num_pair = 0;
  } else {
    loop_max = num_pair;
    /* Set how many primers will be printed */
    print_fwd = num_pair;
    print_rev = num_pair;
    if (num_int != 0) {
      print_int = num_pair;
    }
  }

  output_int(out, "PRIMER_LEFT_NUM_RETURNED", "", "", print_fwd);
  output_int(out, "PRIMER_RIGHT_NUM_RETURNED", "", "", print_rev);
  output_int(out, "PRIMER_INTERNAL_NUM_RETURNED", "", "", print_int);
  output_int(out, "PRIMER_PAIR_NUM_RETURNED", "", "", num_pair);
  if (0 != target.status) {
    return target.status;
  }
  
  /* --------------------------------------- */
  /* Start of the loop printing all pairs or primers or oligos */
  for(i=0; i<loop_max; i++) {
    /* Stop when output asked to */
    if (0 != target.status) {
      break;
    }
    /* What needs to be printed */
    /* The conditions for primer lists */

    if (retval->output_type == primer_list) {
      /* Attach the selected primers to the pointers */
      fwd = &retval->fwd.oligo[i];
      rev = &retval->rev.oligo[i];
      intl = &retval->intl.oligo[i];
      /* Do fwd oligos have to be printed? */
      if ((pa->pick_left_primer) && (i < print_fwd)) {
        go_fwd = 1;
      } else {
        go_fwd = 0;
      }
      /* Do rev oligos have to be printed? */
      if ((pa->pick_right_primer) && (i < print_rev)) {
        go_rev = 1;
      } else {
        go_rev = 0;
      }
      /* Do int oligos have to be printed? */
      if ((pa->pick_internal_oligo) && (i < print_int)) {
        go_int = 1;
      } else {
        go_int = 0;
      }
    }  else {
      /* We will print primer pairs or pairs plus internal oligos */
      /* Get pointers to the primer_rec's that we will print */
      fwd  = retval->best_pairs.pairs[i].left;
      rev  = retval->best_pairs.pairs[i].right;
      intl = retval->best_pairs.pairs[i].intl;
      /* Pairs must have fwd and rev primers */
      go_fwd = 1;
      go_rev = 1;
      /* Do hyb oligos have to be printed? */
      if (pa->pick_internal_oligo == 1) {
        go_int = 1;
      } else {
        go_int = 0;
      }
    }
      
    /* Get the number for primer counting in suffix[0] */
    snprintf(suffix, 100, "_%d", i);
    
    /* Print out the Pair Penalties */
    if (retval->output_type == primer_pairs) {
      output_double(out, "PRIMER_PAIR", suffix, "_PENALTY",
                    retval->best_pairs.pairs[i].pair_quality, 6);
    }

    /* Print single primer penalty */
    if (go_fwd == 1) {
      output_double(out, "PRIMER_LEFT", suffix, "_PENALTY", fwd->quality, 6);
    }
    if (go_rev == 1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_PENALTY", rev->quality, 6);
    }
    if (go_int == 1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_PENALTY",
                    intl->quality, 6);
    }

    /* Print the oligo_problems */
    if (go_fwd == 1 && p3_ol_has_any_problem(fwd)) {
      output_string(out, "PRIMER_LEFT", suffix, "_PROBLEMS",
                    p3_get_ol_problem_string(fwd));
    }
    if (go_rev == 1 && p3_ol_has_any_problem(rev)) {
      output_string(out, "PRIMER_RIGHT", suffix, "_PROBLEMS",
                    p3_get_ol_problem_string(rev));
    }
    if (go_int == 1 && p3_ol_has_any_problem(intl)) {
      output_string(out, "PRIMER_INTERNAL", suffix, "_PROBLEMS",
                    p3_get_ol_problem_string(intl));
    }

    /* Print primer sequences. */
    if (go_fwd == 1) {
      output_string(out, "PRIMER_LEFT", suffix, "_SEQUENCE",
                    pr_oligo_overhang_sequence(sa, fwd));
    }
    if (go_rev == 1) {
      output_string(out, "PRIMER_RIGHT", suffix, "_SEQUENCE",
                    pr_oligo_rev_c_overhang_sequence(sa, rev));
    }
    if(go_int == 1) {
      if (intl->rev_comp > 0) {
        output_string(out, "PRIMER_INTERNAL", suffix, "_SEQUENCE",
                      pr_internal_rev_c_sequence(sa,intl));
        output_int(out, "PRIMER_INTERNAL", suffix, "_REVERSE_COMPLEMENTED",
                   intl->rev_comp);
      } else {
        output_string(out, "PRIMER_INTERNAL", suffix, "_SEQUENCE",
                      pr_oligo_sequence(sa,intl));
      }
    }
    /* Print primer start and length */
    if (go_fwd == 1) {
      output_int_pair(out, "PRIMER_LEFT", suffix, "",
                      fwd->start + incl_s + first_base_index, fwd->length);
    }
    if (go_rev == 1) {
      output_int_pair(out, "PRIMER_RIGHT", suffix, "",
                      rev->start + incl_s + first_base_index, rev->length);
    }
    if (go_int == 1) {
      output_int_pair(out, "PRIMER_INTERNAL", suffix, "",
                      intl->start + incl_s + first_base_index, intl->length);
    }

    /* Print primer Tm */
    if (go_fwd == 1) {
      output_double(out, "PRIMER_LEFT", suffix, "_TM", fwd->temp, 3);
    }
    if (go_rev == 1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_TM", rev->temp, 3);
    }
    if (go_int == 1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_TM", intl->temp, 3);
    }

    /* Print fraction bound at the annealing temperature */
    if ((pa->annealing_temp > 0.0) && (pa->salt_corrections != 2)) {
      if ((go_fwd == 1) && (fwd->bound > 0.0)) {
        output_double(out, "PRIMER_LEFT", suffix, "_BOUND", fwd->bound, 3);
      }
      if ((go_rev == 1) && (rev->bound > 0.0)) {
        output_double(out, "PRIMER_RIGHT", suffix, "_BOUND", rev->bound, 3);
      }
      if ((go_int == 1) && (intl->bound > 0.0)) {
        output_double(out, "PRIMER_INTERNAL", suffix, "_BOUND",
                      intl->bound, 3);
      }
    }

    /* Print primer GC content */
    if (go_fwd == 1) {
      output_double(out, "PRIMER_LEFT", suffix, "_GC_PERCENT",
                    fwd->gc_content, 3);
    }
    if (go_rev == 1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_GC_PERCENT",
                    rev->gc_content, 3);
    }
    if (go_int == 1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_GC_PERCENT",
                    intl->gc_content, 3);
    }

    /* Print primer self_any*/
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_LEFT", suffix, "_SELF_ANY", fwd->self_any, 2);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_RIGHT", suffix, "_SELF_ANY",
                    rev->self_any, 2);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_SELF_ANY",
                    intl->self_any, 2);
    }
    /* Print primer self_any thermodynamical approach */
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_SELF_ANY_TH",
                    intl->self_any, 2);
    }
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_LEFT", suffix, "_SELF_ANY_TH",
                    fwd->self_any, 2);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_SELF_ANY_TH",
                    rev->self_any, 2);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->self_any_struct != NULL) {
      output_string(out, "PRIMER_LEFT", suffix, "_SELF_ANY_STRUCT",
                    fwd->self_any_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->self_any_struct != NULL) {
      output_string(out, "PRIMER_RIGHT", suffix, "_SELF_ANY_STRUCT",
                    rev->self_any_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->self_any_struct != NULL) {
      output_string(out, "PRIMER_INTERNAL", suffix, "_SELF_ANY_STRUCT",
                    intl->self_any_struct);
    }

    /* Print primer self_end and secondary structures*/
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_LEFT", suffix, "_SELF_END", fwd->self_end, 2);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_RIGHT", suffix, "_SELF_END",
                    rev->self_end, 2);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_SELF_END",
                    intl->self_end, 2);
    }
    /* Print primer self_end thermodynamical approach */
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_SELF_END_TH",
                    intl->self_end, 2);
    }
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_LEFT", suffix, "_SELF_END_TH",
                    fwd->self_end, 2);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_SELF_END_TH",
                    rev->self_end, 2);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->self_end_struct != NULL) {
      output_string(out, "PRIMER_LEFT", suffix, "_SELF_END_STRUCT",
                    fwd->self_end_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->self_end_struct != NULL) {
      output_string(out, "PRIMER_RIGHT", suffix, "_SELF_END_STRUCT",
                    rev->self_end_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->self_end_struct != NULL) {
      output_string(out, "PRIMER_INTERNAL", suffix, "_SELF_END_STRUCT",
                    intl->self_end_struct);
    }

    /* Print primer hairpin */
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_LEFT", suffix, "_HAIRPIN_TH",
                    fwd->hairpin_th, 2);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_HAIRPIN_TH",
                    rev->hairpin_th, 2);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_double(out, "PRIMER_INTERNAL", suffix, "_HAIRPIN_TH",
                    intl->hairpin_th, 2);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->hairpin_struct != NULL) {
      output_string(out, "PRIMER_LEFT", suffix, "_HAIRPIN_STRUCT",
                    fwd->hairpin_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->hairpin_struct != NULL) {
      output_string(out, "PRIMER_RIGHT", suffix, "_HAIRPIN_STRUCT",
                    rev->hairpin_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->hairpin_struct != NULL) {
      output_string(out, "PRIMER_INTERNAL", suffix, "_HAIRPIN_STRUCT",
                    intl->hairpin_struct);
    }

    /*Print out primer mispriming scores */
     if (seq_lib_num_seq(pa->p_args.repeat_lib) > 0) {
       if (go_fwd == 1) {
         output_double_string(out, "PRIMER_LEFT", suffix, "_LIBRARY_MISPRIMING",
                              fwd->repeat_sim.score[fwd->repeat_sim.max], 2, fwd->repeat_sim.name);
       }
       if (go_rev == 1) {
         output_double_string(out, "PRIMER_RIGHT", suffix, "_LIBRARY_MISPRIMING",
                              rev->repeat_sim.score[rev->repeat_sim.max], 2, rev->repeat_sim.name);
       }
       if (retval->output_type == primer_pairs) {
         output_double_string(out, "PRIMER_PAIR", suffix, "_LIBRARY_MISPRIMING",
                              retval->best_pairs.pairs[i].repeat_sim, 2, retval->best_pairs.pairs[i].rep_name);
       }
     }
                
     /* Print out internal oligo mispriming scores */
     if (go_int == 1 && seq_lib_num_seq(pa->o_args.repeat_lib) > 0) {
       output_double_string(out, "PRIMER_INTERNAL", suffix, "_LIBRARY_MISHYB",
                            intl->repeat_sim.score[intl->repeat_sim.max], 2, intl->repeat_sim.name);
     }

    /* If a sequence quality was provided, print it*/
    if (NULL != sa->quality){
      if (go_fwd == 1) {
        output_int(out, "PRIMER_LEFT", suffix, "_MIN_SEQ_QUALITY",
                   fwd->seq_quality);
        output_int(out, "PRIMER_LEFT", suffix, "_MIN_END_SEQ_QUALITY",
                   fwd->seq_end_quality);
      }
      if (go_rev == 1) {
        output_int(out, "PRIMER_RIGHT", suffix, "_MIN_SEQ_QUALITY",
                   rev->seq_quality);
        output_int(out, "PRIMER_RIGHT", suffix, "_MIN_END_SEQ_QUALITY",
                   rev->seq_end_quality);
      }
      if (go_int == 1 && (retval->output_type == primer_list)) {
        output_int(out, "PRIMER_INTERNAL", suffix, "_MIN_SEQ_QUALITY",
                   intl->seq_quality);
      }
      /* Has to be here and in primer pairs for backward compatibility */
    }
        
    /* Print position penalty, this is for backward compatibility */
    if (!_PR_DEFAULT_POSITION_PENALTIES(pa)
        || !PR_START_CODON_POS_IS_NULL(sa)){
      if (go_fwd == 1) {
        output_double(out, "PRIMER_LEFT", suffix, "_POSITION_PENALTY",
                      fwd->position_penalty, 6);
      }
      if (go_rev == 1) {
        output_double(out, "PRIMER_RIGHT", suffix, "_POSITION_PENALTY",
                      rev->position_penalty, 6);
      }
    }
        
    /* Print primer end stability */
    if (go_fwd == 1) {
      output_double(out, "PRIMER_LEFT", suffix, "_END_STABILITY",
                    fwd->end_stability, 4);
    }
    if (go_rev == 1) {
      output_double(out, "PRIMER_RIGHT", suffix, "_END_STABILITY",
                    rev->end_stability, 4);
    }

    /* Print primer template mispriming */
    if ( (pa->thermodynamic_template_alignment == 0) && (go_fwd == 1) && 
         (oligo_max_template_mispriming(fwd) != ALIGN_SCORE_UNDEF)) {
      output_double(out, "PRIMER_LEFT", suffix, "_TEMPLATE_MISPRIMING",
                    oligo_max_template_mispriming(fwd), 4);
    }
    if ( (pa->thermodynamic_template_alignment == 0) && (go_rev == 1) && 
         (oligo_max_template_mispriming(rev) != ALIGN_SCORE_UNDEF)) {
      output_double(out, "PRIMER_RIGHT", suffix, "_TEMPLATE_MISPRIMING",
                    oligo_max_template_mispriming(rev), 4);
    }

    /* Print primer template mispriming, thermodynamical approach*/
    if ( (pa->thermodynamic_template_alignment == 1) && (go_fwd == 1) &&
         (oligo_max_template_mispriming_thermod(fwd) != ALIGN_SCORE_UNDEF)) {
      output_double(out, "PRIMER_LEFT", suffix, "_TEMPLATE_MISPRIMING_TH",
                    oligo_max_template_mispriming_thermod(fwd), 4);
    }
    if ( (pa->thermodynamic_template_alignment == 1) && (go_rev == 1) &&
         (oligo_max_template_mispriming_thermod(rev) != ALIGN_SCORE_UNDEF)) {
      output_double(out, "PRIMER_RIGHT", suffix, "_TEMPLATE_MISPRIMING_TH",
                    oligo_max_template_mispriming_thermod(rev), 4);
    }
    /* Print primer secondary structures*/
    if ((go_fwd == 1) && (pa->show_secondary_structure_alignment==1) && 
        (oligo_max_template_mispriming_struct(fwd) != NULL)) {
      output_string(out, "PRIMER_LEFT", suffix, "_TEMPLATE_MISPRIMING_STRUCT",
                    oligo_max_template_mispriming_struct(fwd));
    }
    if ((go_rev == 1) && (pa->show_secondary_structure_alignment==1) &&
        (oligo_max_template_mispriming_struct(rev) != NULL)) {
      output_string(out, "PRIMER_RIGHT", suffix, "_TEMPLATE_MISPRIMING_STRUCT",
                    oligo_max_template_mispriming_struct(rev));
    }

     /************************************************************************************/
     /* Print the pair parameters*/
    if (retval->output_type == primer_pairs) {
      if (go_int == 1 && NULL != sa->quality) /* FIX ME - Update the tests */ {
        output_int(out, "PRIMER_INTERNAL", suffix, "_MIN_SEQ_QUALITY",
                   intl->seq_quality);
      }
      /* Print pair comp_any */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_double(out, "PRIMER_PAIR", suffix, "_COMPL_ANY",
                       retval->best_pairs.pairs[i].compl_any, 2);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_double(out, "PRIMER_PAIR", suffix, "_COMPL_ANY_TH",
                       retval->best_pairs.pairs[i].compl_any, 2);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_any_struct != NULL) {
         output_string(out, "PRIMER_PAIR", suffix, "_COMPL_ANY_STRUCT",
                       retval->best_pairs.pairs[i].compl_any_struct);
       }
       /* Print pair comp_end */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_double(out, "PRIMER_PAIR", suffix, "_COMPL_END",
                       retval->best_pairs.pairs[i].compl_end, 2);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_double(out, "PRIMER_PAIR", suffix, "_COMPL_END_TH",
                       retval->best_pairs.pairs[i].compl_end, 2);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_end_struct != NULL) {
         output_string(out, "PRIMER_PAIR", suffix, "_COMPL_END_STRUCT",
                       retval->best_pairs.pairs[i].compl_end_struct);
       }
       /* Print product size */
       int product_size = retval->best_pairs.pairs[i].product_size;
       if (NULL != sa->overhang_left) {
         product_size += strlen(sa->overhang_left);
       }
       if (NULL != sa->overhang_right) {
         product_size += strlen(sa->overhang_right);
       }
       output_int(out, "PRIMER_PAIR", suffix, "_PRODUCT_SIZE", product_size);
       /* Print the product Tm if a Tm range is defined */
       if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM ||
           pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM) {
         output_double(out, "PRIMER_PAIR", suffix, "_PRODUCT_TM",
                       retval->best_pairs.pairs[i].product_tm, 4);
         
         output_double(out, "PRIMER_PAIR", suffix, "_PRODUCT_TM_OLIGO_TM_DIFF",
                       retval->best_pairs.pairs[i].product_tm_oligo_tm_diff, 4);
         
         output_double(out, "PRIMER_PAIR", suffix, "_T_OPT_A",
                       retval->best_pairs.pairs[i].t_opt_a, 4);
       } else {
         output_double(out, "PRIMER_PAIR", suffix, "_PRODUCT_TM",
                       retval->best_pairs.pairs[i].product_tm, 1);
       }
      
      /* Print the primer pair template mispriming */
      if ((pa->thermodynamic_template_alignment == 0) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
        output_double(out, "PRIMER_PAIR", suffix, "_TEMPLATE_MISPRIMING",
                      retval->best_pairs.pairs[i].template_mispriming, 2);
      }
       /* Print the primer pair template mispriming. Thermodynamic approach.  */
       if ((pa->thermodynamic_template_alignment == 1) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
         output_double(out, "PRIMER_PAIR", suffix, "_TEMPLATE_MISPRIMING_TH",
                       retval->best_pairs.pairs[i].template_mispriming, 2);
       }

    } /* End of print parameters of primer pairs */
        
  } /* End of the big loop printing all data */

  return target.status;
}

/* Print the data for chosen primer pairs to stdout in "boulderio" format. */
int
print_boulder(const p3_global_settings *pa,
              const seq_args *sa,
              const p3retval *retval,
              int   explain_flag)
{
  if (p3_output_record(pa, sa, retval, explain_flag, print_tag, NULL)) {
    /* print_tag() always returns 0 */
    fprintf(stderr, "primer3: out of memory\n");
    return P3_EXIT_OUT_OF_MEMORY;
  }
  /* End the print with newline and flush all buffers */
  printf("=\n");
  return flush_stdout();
}

int
print_boulder_error(const char *err) 
{
  printf("PRIMER_ERROR=%s\n=\n", err);
  return flush_stdout();
}

int
print_boulder_warning(const char *err) 
{
  printf("PRIMER_WARNING=%s\n", err);
  return flush_stdout();
}

static int
flush_stdout(void)
{
  if (fflush(stdout) == EOF) {
    perror("fflush(stdout) failed");
    return P3_EXIT_OUTPUT_ERROR;
  }
  return P3_EXIT_OK;
}

/* The p3_output_fn of print_boulder(). Write errors are found by
   flush_stdout(). */
static int
print_tag(void *ctx, const char *tag, const p3_output_value *value)
{
  (void) ctx;
  switch (value->type) {
  case p3_value_string:
    printf("%s=%s\n", tag, value->string);
    break;
  case p3_value_int:
    printf("%s=%d\n", tag, value->integer[0]);
    break;
  case p3_value_int_pair:
    printf("%s=%d,%d\n", tag, value->integer[0], value->integer[1]);
    break;
  case p3_value_double:
    printf("%s=%.*f\n", tag, value->precision, value->number);
    break;
  case p3_value_double_string:
    printf("%s=%.*f, %s\n", tag, value->precision, value->number,
           value->string);
    break;
  }
  return 0;
}

/* Send one tag, whose name is tag_start, suffix and tag_end. */
static void
output_value(output_target *out, const char *tag_start, const char *suffix,
             const char *tag_end, const p3_output_value *value)
{
  /* The longest tag has about 50 characters */
  char tag[200];

  if (0 == out->status) {
    snprintf(tag, sizeof(tag), "%s%s%s", tag_start, suffix, tag_end);
    out->status = out->fn(out->ctx, tag, value);
    /* Negative values would look like P3_OUTPUT_OUT_OF_MEMORY */
    PR_ASSERT(out->status >= 0);
  }
}

static void
output_string(output_target *out, const char *tag_start, const char *suffix,
              const char *tag_end, const char *string)
{
  p3_output_value value = {p3_value_string, NULL, {0, 0}, 0.0, 0};

  value.string = string;
  output_value(out, tag_start, suffix, tag_end, &value);
}

static void
output_int(output_target *out, const char *tag_start, const char *suffix,
           const char *tag_end, int integer)
{
  p3_output_value value = {p3_value_int, NULL, {0, 0}, 0.0, 0};

  value.integer[0] = integer;
  output_value(out, tag_start, suffix, tag_end, &value);
}

static void
output_int_pair(output_target *out, const char *tag_start, const char *suffix,
                const char *tag_end, int value1, int value2)
{
  p3_output_value value = {p3_value_int_pair, NULL, {0, 0}, 0.0, 0};

  value.integer[0] = value1;
  value.integer[1] = value2;
  output_value(out, tag_start, suffix, tag_end, &value);
}

static void
output_double(output_target *out, const char *tag_start, const char *suffix,
              const char *tag_end, double number, int precision)
{
  p3_output_value value = {p3_value_double, NULL, {0, 0}, 0.0, 0};

  value.number = number;
  value.precision = precision;
  output_value(out, tag_start, suffix, tag_end, &value);
}

static void
output_double_string(output_target *out, const char *tag_start,
                     const char *suffix, const char *tag_end, double number,
                     int precision, const char *string)
{
  p3_output_value value = {p3_value_double_string, NULL, {0, 0}, 0.0, 0};

  value.string = string;
  value.number = number;
  value.precision = precision;
  output_value(out, tag_start, suffix, tag_end, &value);
}

static void
output_all_explain(output_target *out,
                   const p3_global_settings *pa,
                   const seq_args *sa,
                   const p3retval *retval)
{
  if (pa->pick_left_primer == 1
      && !(pa->pick_anyway && sa->left_input)) {
    output_string(out, "PRIMER_LEFT_EXPLAIN", "", "",
                  p3_get_oligo_array_explain_string(p3_get_rv_fwd(retval)));
  }

  if (pa->pick_right_primer == 1
      && !(pa->pick_anyway && sa->right_input)) {
    output_string(out, "PRIMER_RIGHT_EXPLAIN", "", "",
                  p3_get_oligo_array_explain_string(p3_get_rv_rev(retval)));
  }

  if ( pa->pick_internal_oligo == 1
      && !(pa->pick_anyway && sa->internal_input)) {
    output_string(out, "PRIMER_INTERNAL_EXPLAIN", "", "",
                  p3_get_oligo_array_explain_string(p3_get_rv_intl(retval)));
  }

  if (pa->pick_right_primer == 1 
      && pa->pick_left_primer == 1) {
    output_string(out, "PRIMER_PAIR_EXPLAIN", "", "",
                  p3_get_pair_array_explain_string(p3_get_rv_best_pairs(retval)));
  }
}
