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

#ifndef BOULDER_OUTPUT_H
#define BOULDER_OUTPUT_H 1
#include "libprimer3.h"

#ifdef __cplusplus
  extern "C" {
#endif

/* The kinds of values in the output. The comments show how
   print_boulder() prints them. */
typedef enum p3_output_value_type {
  p3_value_string        = 0,  /* string */
  p3_value_int           = 1,  /* integer[0] */
  p3_value_int_pair      = 2,  /* integer[0],integer[1] */
  p3_value_double        = 3,  /* number */
  p3_value_double_string = 4   /* number, string */
} p3_output_value_type;

typedef struct p3_output_value {
  p3_output_value_type type;
  const char *string;
  int integer[2];
  double number;   /* not rounded */
  int precision;   /* Digits after the decimal point that
                      print_boulder() prints of number */
} p3_output_value;

/* Receives one output tag. ctx is the argument of p3_output_record().
   tag, value and value->string are valid only during the call. Returns 0
   to continue and a positive value to stop. Negative values are reserved
   for the library (P3_OUTPUT_OUT_OF_MEMORY). */
typedef int (*p3_output_fn)(void *ctx,
                            const char *tag,
                            const p3_output_value *value);

#define P3_OUTPUT_OUT_OF_MEMORY (-1)

/*
 * Call output for every tag that print_boulder() prints, in the same
 * order, so that a program that uses the library gets the results
 * without parsing text. If retval contains errors, the last tag is
 * PRIMER_ERROR. Prints nothing and does not end the program. Returns 0,
 * the value with which output stopped, or P3_OUTPUT_OUT_OF_MEMORY.
 */
int    p3_output_record(const p3_global_settings *,
                        const seq_args *,
                        const p3retval *,
                        int   explain_flag,
                        p3_output_fn output,
                        void *ctx);

/* These print to stdout and return P3_EXIT_OK, or after an error, which
   they report on stderr, the exit code for it (see p3_exit_codes.h). */
int    print_boulder(const p3_global_settings *, 
                     const seq_args *, 
                     const p3retval *,
                     int   explain_flag);

int    print_boulder_error(const char *err);
int    print_boulder_warning(const char *err);

#ifdef __cplusplus
  }
#endif

#endif
