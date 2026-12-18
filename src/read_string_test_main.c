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

/* Test program for read_boulder_record_from_string(), run by
   ../test/string_test.pl: reads the whole input file into memory and
   then does what primer3_core --strict_tags does without further
   options. It must print what primer3_core prints. Template masking is
   not supported, and P3_FILE_FLAG=1 writes no files. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "read_boulder.h"
#include "print_boulder.h"
#include "p3_exit_codes.h"

static void
out_of_memory_exit(void)
{
  fprintf(stderr, "read_string_test: out of memory\n");
  exit(P3_EXIT_OUT_OF_MEMORY);
}

/* Returns the content of the file as a string. The file is opened in
   binary mode, so that Windows line ends reach the parser. */
static char *
read_file(const char *file_name)
{
  FILE *file = fopen(file_name, "rb");
  size_t size = 4096, used = 0, n;
  char *text, *new_text;

  if (NULL == file) {
    fprintf(stderr, "Error opening file %s\n", file_name);
    exit(P3_EXIT_INPUT_ERROR);
  }
  text = (char *) malloc(size);
  if (NULL == text) {
    out_of_memory_exit();
  }
  while ((n = fread(text + used, 1, size - used - 1, file)) > 0) {
    used += n;
    if (used == size - 1) {
      size *= 2;
      new_text = (char *) realloc(text, size);
      if (NULL == new_text) {
        out_of_memory_exit();
      }
      text = new_text;
    }
  }
  if (ferror(file)) {
    fprintf(stderr, "Error reading file %s\n", file_name);
    exit(P3_EXIT_INPUT_ERROR);
  }
  fclose(file);
  text[used] = '\0';
  return text;
}

/* Records read into different settings must not affect each other: after
   a check_primers record, the next settings keep their own flags.
   Returns 1 if they do. */
static int
settings_are_independent(void)
{
  const int strict_tags = 1;
  const char *check =
    "PRIMER_TASK=check_primers\nPRIMER_PICK_INTERNAL_OLIGO=1\n"
    "SEQUENCE_PRIMER=ACGTACGTACGTACGTACGT\n=\n";
  const char *empty = "SEQUENCE_ID=x\n=\n";
  const char *input[2];
  p3_global_settings *pa;
  seq_args *sa;
  pr_append_str fatal_err, nonfatal_err, warnings;
  read_boulder_record_results res = {0, 0};
  int i, pick_internal = 0;

  input[0] = check;
  input[1] = empty;
  for (i = 0; i < 2; i++) {
    init_pr_append_str(&fatal_err);
    init_pr_append_str(&nonfatal_err);
    init_pr_append_str(&warnings);
    pa = p3_create_global_settings();
    sa = create_seq_arg();
    if (NULL == pa || NULL == sa) {
      out_of_memory_exit();
    }
    read_boulder_record_from_string(&input[i], &strict_tags, 0,
                                    all_parameters, pa, sa, &fatal_err,
                                    &nonfatal_err, &warnings, &res);
    pick_internal = pa->pick_internal_oligo;
    destroy_seq_args(sa);
    p3_destroy_global_settings(pa);
    destroy_pr_append_str_data(&fatal_err);
    destroy_pr_append_str_data(&nonfatal_err);
    destroy_pr_append_str_data(&warnings);
  }
  return pick_internal == 0;
}

int
main(int argc, char *argv[])
{
  const int strict_tags = 1;
  int input_found = 0;
  int found;
  int exit_code = P3_EXIT_OK;
  char *text;
  const char *next;
  p3_global_settings *pa;
  seq_args *sa = NULL;
  p3retval *retval = NULL;
  pr_append_str fatal_err, nonfatal_err, warnings;
  /* Defaults of primer3_core: PRIMER_EXPLAIN_FLAG=1, P3_FILE_FLAG=0 */
  read_boulder_record_results res = {1, 0};

  if (argc != 2) {
    fprintf(stderr, "USAGE: %s input_file | --independent\n", argv[0]);
    return P3_EXIT_USAGE;
  }
  if (!strcmp(argv[1], "--independent")) {
    if (settings_are_independent()) {
      return P3_EXIT_OK;
    }
    return 1;
  }
  text = read_file(argv[1]);
  next = text;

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

    found = read_boulder_record_from_string(&next, &strict_tags, 1,
                                            all_parameters, pa, sa,
                                            &fatal_err, &nonfatal_err,
                                            &warnings, &res);
    if (P3_READ_OUT_OF_MEMORY == found) {
      out_of_memory_exit();
    }
    if (0 == found) {
      break;
    }
    input_found = 1;

    if (!pr_is_empty(&fatal_err)) {
      print_boulder_error(pr_append_str_chars(&fatal_err));
      exit_code = P3_EXIT_INPUT_ERROR;
      break;
    }
    if (!pr_is_empty(&nonfatal_err)) {
      print_boulder_error(pr_append_str_chars(&nonfatal_err));
    } else {
      p3_set_gs_primer_explain_flag(pa, res.explain_flag);
      p3_set_gs_primer_file_flag(pa, res.file_flag);
      retval = choose_primers(pa, sa);
      if (NULL == retval) {
        out_of_memory_exit();
      }
      print_boulder(pa, sa, retval, res.explain_flag);
      destroy_secondary_structures(pa, retval);
      destroy_p3retval(retval);
      retval = NULL;
    }
    destroy_seq_args(sa);
    sa = NULL;
  }

  destroy_seq_args(sa);
  destroy_thal_structures();
  destroy_dpal_thal_arg_holder();
  p3_destroy_global_settings(pa);
  destroy_pr_append_str_data(&fatal_err);
  destroy_pr_append_str_data(&nonfatal_err);
  destroy_pr_append_str_data(&warnings);
  free(text);
  if (!input_found) {
    return P3_EXIT_EMPTY_INPUT;
  }
  return exit_code;
}
