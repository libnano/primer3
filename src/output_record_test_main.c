/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008,2009,
              2010,2011,2012
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky.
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

/* Test program for p3_output_record(), run by ../test/output_test.pl.

   output_record_test input_file
     Does what primer3_core --strict_tags does without further options,
     but prints the tags from the typed values it gets from
     p3_output_record(). It must print what primer3_core prints.

   output_record_test --check input_file
     Checks the values: ctx reaches the callback, strings are set, at
     least one number has more digits than print_boulder() prints, and
     PRIMER_ERROR is the last tag. Prints "ok" or what is wrong.

   output_record_test --stop N input_file
     The callback returns 7 at its Nth call of a record. Checks that
     p3_output_record() then returns 7 and makes no further calls, and
     that records with fewer tags end normally. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "read_boulder.h"
#include "print_boulder.h"
#include "p3_exit_codes.h"

#define STOP_VALUE 7

typedef struct test_state {
  int mode;           /* 0: print, 1: check, 2: stop */
  int calls;          /* calls of the callback in this record */
  int stop_at;        /* --stop: the call that returns STOP_VALUE */
  int unrounded;      /* numbers with more digits than printed */
  int error_seen;     /* PRIMER_ERROR was sent */
  int tag_after_error;
  int bad_value;
} test_state;

static void
out_of_memory_exit(void)
{
  fprintf(stderr, "output_record_test: out of memory\n");
  exit(P3_EXIT_OUT_OF_MEMORY);
}

static void
print_value(const char *tag, const p3_output_value *value)
{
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
}

/* Returns 1 if number has more digits than precision keeps */
static int
is_unrounded(double number, int precision)
{
  char text[64];

  snprintf(text, sizeof(text), "%.*f", precision, number);
  return fabs(strtod(text, NULL) - number) > 1e-12;
}

static int
receive(void *ctx, const char *tag, const p3_output_value *value)
{
  test_state *state = (test_state *) ctx;

  state->calls++;
  if (state->error_seen) {
    state->tag_after_error = 1;
  }
  if (!strcmp(tag, "PRIMER_ERROR")) {
    state->error_seen = 1;
  }
  if ((p3_value_string == value->type
       || p3_value_double_string == value->type)
      && NULL == value->string) {
    state->bad_value = 1;
  }
  if ((p3_value_double == value->type
       || p3_value_double_string == value->type)
      && is_unrounded(value->number, value->precision)) {
    state->unrounded++;
  }
  if (0 == state->mode) {
    print_value(tag, value);
  }
  if (2 == state->mode && state->calls == state->stop_at) {
    return STOP_VALUE;
  }
  return 0;
}

int
main(int argc, char *argv[])
{
  const int strict_tags = 1;
  int input_found = 0;
  int exit_code = P3_EXIT_OK;
  int checks_ok = 1;
  int stopped = 0;
  int status;
  const char *file_name;
  FILE *input;
  p3_global_settings *pa;
  seq_args *sa = NULL;
  p3retval *retval = NULL;
  pr_append_str fatal_err, nonfatal_err, warnings;
  /* Defaults of primer3_core: PRIMER_EXPLAIN_FLAG=1, P3_FILE_FLAG=0 */
  read_boulder_record_results res = {1, 0};
  test_state state;

  memset(&state, 0, sizeof(state));
  if (argc == 2) {
    file_name = argv[1];
  } else if (argc == 3 && !strcmp(argv[1], "--check")) {
    state.mode = 1;
    file_name = argv[2];
  } else if (argc == 4 && !strcmp(argv[1], "--stop")) {
    state.mode = 2;
    state.stop_at = atoi(argv[2]);
    file_name = argv[3];
  } else {
    fprintf(stderr, "USAGE: %s [--check | --stop N] input_file\n", argv[0]);
    return P3_EXIT_USAGE;
  }
  input = fopen(file_name, "r");
  if (NULL == input) {
    fprintf(stderr, "Error opening file %s\n", file_name);
    return P3_EXIT_INPUT_ERROR;
  }

  init_pr_append_str(&fatal_err);
  init_pr_append_str(&nonfatal_err);
  init_pr_append_str(&warnings);
  pa = p3_create_global_settings();
  if (NULL == pa) {
    out_of_memory_exit();
  }

  while (1) {
    sa = create_seq_arg();
    if (NULL == sa) {
      out_of_memory_exit();
    }
    pr_set_empty(&fatal_err);
    pr_set_empty(&nonfatal_err);
    pr_set_empty(&warnings);

    if (!read_boulder_record(input, &strict_tags, 0 == state.mode,
                             all_parameters, pa, sa, &fatal_err,
                             &nonfatal_err, &warnings, &res)) {
      break;
    }
    input_found = 1;

    if (!pr_is_empty(&fatal_err)) {
      if (0 == state.mode) {
        print_boulder_error(pr_append_str_chars(&fatal_err));
      }
      exit_code = P3_EXIT_INPUT_ERROR;
      break;
    }
    if (!pr_is_empty(&nonfatal_err)) {
      if (0 == state.mode) {
        print_boulder_error(pr_append_str_chars(&nonfatal_err));
      }
    } else {
      p3_set_gs_primer_explain_flag(pa, res.explain_flag);
      p3_set_gs_primer_file_flag(pa, res.file_flag);
      retval = choose_primers(pa, sa);
      if (NULL == retval) {
        out_of_memory_exit();
      }
      state.calls = 0;
      state.error_seen = 0;
      status = p3_output_record(pa, sa, retval, res.explain_flag,
                                receive, &state);
      if (0 == state.mode) {
        printf("=\n");
      }
      if (P3_OUTPUT_OUT_OF_MEMORY == status) {
        out_of_memory_exit();
      }
      if (2 == state.mode) {
        /* A record with fewer tags ends normally */
        if (STOP_VALUE == status && state.calls == state.stop_at) {
          stopped = 1;
        } else if (0 != status || state.calls >= state.stop_at) {
          printf("returned %d after %d calls\n", status, state.calls);
          checks_ok = 0;
        }
      } else if (0 != status) {
        printf("returned %d\n", status);
        checks_ok = 0;
      }
      destroy_secondary_structures(pa, retval);
      destroy_p3retval(retval);
      retval = NULL;
    }
    destroy_seq_args(sa);
    sa = NULL;
  }

  if (1 == state.mode) {
    if (0 == state.unrounded) {
      printf("all numbers were rounded\n");
      checks_ok = 0;
    }
    if (state.tag_after_error) {
      printf("a tag followed PRIMER_ERROR\n");
      checks_ok = 0;
    }
    if (state.bad_value) {
      printf("a string value was NULL\n");
      checks_ok = 0;
    }
  }
  if (2 == state.mode && !stopped) {
    printf("no record had %d tags\n", state.stop_at);
    checks_ok = 0;
  }
  if (0 != state.mode && checks_ok) {
    printf("ok\n");
  }

  fclose(input);
  destroy_seq_args(sa);
  destroy_thal_structures();
  destroy_dpal_thal_arg_holder();
  p3_destroy_global_settings(pa);
  destroy_pr_append_str_data(&fatal_err);
  destroy_pr_append_str_data(&nonfatal_err);
  destroy_pr_append_str_data(&warnings);
  if (NULL != kmer_lists_path) {
    free(kmer_lists_path);
  }
  if (!input_found) {
    return P3_EXIT_EMPTY_INPUT;
  }
  if (!checks_ok) {
    return 1;
  }
  return exit_code;
}
