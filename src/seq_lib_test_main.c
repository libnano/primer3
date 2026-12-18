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

/* Test program for the functions that create a seq_lib from sequences
   in memory, run by ../test/seq_lib_test.pl. Prints one line per check
   and exits with 1 if one failed. The argument is a fasta file; a
   seq_lib built from its content must equal the one that
   read_and_create_seq_lib() creates. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "libprimer3.h"

static int failed = 0;

static void
check(const char *name, int ok)
{
  if (ok) {
    printf("%s... [OK]\n", name);
  } else {
    printf("%s... [FAILED]\n", name);
    failed = 1;
  }
}

static int
same_lib(const seq_lib *a, const seq_lib *b)
{
  int i;

  if (a->seq_num != b->seq_num) {
    return 0;
  }
  for (i = 0; i < a->seq_num; i++) {
    if (strcmp(a->names[i], b->names[i])
        || strcmp(a->seqs[i], b->seqs[i])
        || strcmp(a->rev_compl_seqs[i], b->rev_compl_seqs[i])
        || a->weight[i] != b->weight[i]) {
      return 0;
    }
  }
  return 1;
}

/* Adds the first half of the sequences of lib, i.e. without the reverse
   complements, to a new seq_lib. copies > 1 repeats them, to test that
   the storage grows. */
static seq_lib *
copy_lib(const seq_lib *lib, int copies)
{
  seq_lib *copy = create_empty_seq_lib();
  int i, k;

  if (NULL == copy) {
    return NULL;
  }
  for (k = 0; k < copies; k++) {
    for (i = 0; i < lib->seq_num / 2; i++) {
      if (add_seq_to_seq_lib(copy, lib->seqs[i], lib->names[i], NULL)) {
        destroy_seq_lib(copy);
        return NULL;
      }
    }
  }
  return copy;
}

int
main(int argc, char *argv[])
{
  seq_lib *from_file, *lib;
  int n;

  if (argc != 2) {
    fprintf(stderr, "USAGE: %s fasta_file\n", argv[0]);
    return 1;
  }

  from_file = read_and_create_seq_lib(argv[1], "test library");
  if (NULL == from_file || NULL != from_file->error.data) {
    printf("Cannot read %s [FAILED]\n", argv[1]);
    return 1;
  }
  n = from_file->seq_num / 2;

  lib = copy_lib(from_file, 1);
  check("add sequences", NULL != lib && n > 0 && seq_lib_num_seq(lib) == n);
  check("reverse complement", reverse_complement_seq_lib(lib) == 0);
  check("same as from file", same_lib(from_file, lib));
  check("second reverse complement",
        reverse_complement_seq_lib(lib) == 0 && same_lib(from_file, lib));
  check("add after reverse complement",
        add_seq_to_seq_lib(lib, "ACGT", "late", NULL) == 1
        && NULL != lib->error.data && seq_lib_num_seq(lib) == 2 * n);
  destroy_seq_lib(lib);

  lib = copy_lib(from_file, 1200 / n + 1);
  check("more than the initial storage",
        NULL != lib && seq_lib_num_seq(lib) > 1200
        && reverse_complement_seq_lib(lib) == 0
        && !strcmp(lib->seqs[0], lib->rev_compl_seqs[seq_lib_num_seq(lib) / 2]));
  destroy_seq_lib(lib);
  destroy_seq_lib(from_file);

  lib = create_empty_seq_lib();
  check("empty library",
        NULL != lib && reverse_complement_seq_lib(lib) == 0
        && seq_lib_num_seq(lib) == 0);
  check("weight and white space",
        add_seq_to_seq_lib(lib, "ac gt\n", "a*2.5", NULL) == 0
        && lib->weight[0] == 2.5 && !strcmp(lib->seqs[0], "ACGT")
        && NULL == seq_lib_warning_data(lib));
  check("unrecognized character",
        add_seq_to_seq_lib(lib, "AC!T", "b", "my library") == 0
        && !strcmp(lib->seqs[1], "ACNT")
        && NULL != seq_lib_warning_data(lib)
        && NULL != strstr(seq_lib_warning_data(lib), "in my library, entry b"));
  check("illegal weight",
        add_seq_to_seq_lib(lib, "ACGT", "c*x", NULL) == 1
        && NULL != lib->error.data
        && !strcmp(lib->error.data, "Illegal weight"));
  /* The rejected entries were not added, and the lib can still be used */
  check("usable after an error",
        add_seq_to_seq_lib(lib, " ", "d", NULL) == 1
        && seq_lib_num_seq(lib) == 2
        && add_seq_to_seq_lib(lib, "GGCC", "e", NULL) == 0
        && seq_lib_num_seq(lib) == 3
        && reverse_complement_seq_lib(lib) == 0
        && seq_lib_num_seq(lib) == 6
        && !strcmp(lib->seqs[5], "GGCC"));
  destroy_seq_lib(lib);

  lib = create_empty_seq_lib();
  check("empty sequence",
        NULL != lib && add_seq_to_seq_lib(lib, " ", "d", NULL) == 1
        && NULL != lib->error.data
        && !strcmp(lib->error.data, "Empty sequence"));
  destroy_seq_lib(lib);
  destroy_seq_lib(NULL);

  return failed;
}
