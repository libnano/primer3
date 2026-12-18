/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3 and primer3 software suite.

    Primer3 and the primer3 software suite are free software;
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

#include <ctype.h>       /* toupper() ... */
#include <string.h>      /* memset(), ... */
#include <setjmp.h>      /* longjmp(), ... */
#include <errno.h>
#include "libprimer3.h"  /* Must include libprimer3.h, which
                            includes p3_seq_lib.h */

static void *p3sl_safe_malloc(size_t x);
static void *p3sl_safe_realloc(void *p, size_t x);
static void  p3sl_append_new_chunk(pr_append_str *x, const char *s);
static void  p3sl_append(pr_append_str *x, const char *s);
static int   add_seq(seq_lib *sl,
                     const char *seq,
                     const char *seq_id_plus,
                     const char *errfrag);

static jmp_buf _jmp_buf;

#define P3SL_INIT_BUF_SIZE 1024

#define INIT_LIB_SIZE  500
#define PR_MAX_LIBRARY_WT 100.0

static double parse_seq_name(char *s);
static char   upcase_and_check_char(char *s);
static int    add_reverse_complements(seq_lib  *lib);

/* See comments in p3_seq_lib.h */
int
add_seq_to_seq_lib(seq_lib *lib,
                   const char *seq,
                   const char *seq_id_plus,
                   const char *errfrag)
{
  if (NULL != lib->rev_compl_seqs) {
    if (pr_append_new_chunk_external(&lib->error,
          "Cannot add a sequence after the reverse complements")) {
      return -1;
    }
    return 1;
  }
  if (NULL == errfrag) {
    errfrag = "sequence library";
  }
  return add_seq(lib, seq, seq_id_plus, errfrag);
}

/* See comments in p3_seq_lib.h */
int
reverse_complement_seq_lib(seq_lib *lib)
{
  if (NULL != lib->rev_compl_seqs) {
    return 0; /* Already done */
  }
  return add_reverse_complements(lib);
}

static int
add_seq(seq_lib *sl,
        const char *seq,
        const char *seq_id_plus,
        const char *errfrag) {

  int  i = sl->seq_num;
  int  ss = sl->storage_size;
  char offender;
  char buf[2];
  char *name, *copy;
  char **new_names, **new_seqs;
  double *new_weight;
  double weight;

  /* Check the entry before it is added, so that an error leaves the
     lib as it was. Uses no longjmp(), so that the public functions are
     reentrant. */
  name = (char*) malloc(strlen(seq_id_plus) + 1);
  if (NULL == name) {
    return -1;
  }
  strcpy(name, seq_id_plus);
  weight = parse_seq_name(name);
  if (weight < 0) {
    free(name);
    if (pr_append_new_chunk_external(&sl->error, "Illegal weight")) {
      return -1;
    }
    return 1;
  }

  copy = (char*) malloc(strlen(seq) + 1);
  if (NULL == copy) {
    free(name);
    return -1;
  }
  strcpy(copy, seq);

  /* Removes whitespace, so check for an empty sequence afterwards */
  offender = upcase_and_check_char(copy);
  if (strlen(copy) == 0) {
    free(name);
    free(copy);
    if (pr_append_new_chunk_external(&sl->error, "Empty sequence")) {
      return -1;
    }
    return 1;
  }

  /* We need to allocate more storage */
  if (i >= ss) {
    ss += INIT_LIB_SIZE;
    new_names = (char**) realloc(sl->names, ss*sizeof(*sl->names));
    if (NULL != new_names) {
      sl->names = new_names;
    }
    new_seqs = (char**) realloc(sl->seqs, ss*sizeof(*sl->seqs));
    if (NULL != new_seqs) {
      sl->seqs = new_seqs;
    }
    new_weight = (double*) realloc(sl->weight, ss*sizeof(*sl->weight));
    if (NULL != new_weight) {
      sl->weight = new_weight;
    }
    if (NULL == new_names || NULL == new_seqs || NULL == new_weight) {
      free(name);
      free(copy);
      return -1;
    }
    sl->storage_size = ss;
  }
  sl->names[i] = name;
  sl->seqs[i] = copy;
  sl->weight[i] = weight;
  sl->seq_num = i + 1;

  if ('\0' != offender) {
    buf[0] = offender;
    buf[1] = '\0';
    if (pr_append_new_chunk_external(&sl->warning, "Unrecognized character (")
        || pr_append_external(&sl->warning, buf)
        || pr_append_external(&sl->warning, ") in ")
        || pr_append_external(&sl->warning, errfrag)
        || pr_append_external(&sl->warning, ", entry ")
        || pr_append_external(&sl->warning, seq_id_plus)) {
      return -1;
    }
  }
    
  return 0;
}

/* See comments in p3_seq_lib.h */
seq_lib *
create_empty_seq_lib(void) {
  seq_lib *lib;

  lib = (seq_lib*) malloc(sizeof(*lib));
  if (NULL == lib) {
    return NULL;
  }

  memset(lib, 0, sizeof(*lib));
  lib->repeat_file    = NULL;
  lib->names          = (char**) malloc(INIT_LIB_SIZE*sizeof(*lib->names));
  lib->seqs           = (char**) malloc(INIT_LIB_SIZE*sizeof(*lib->seqs));
  /* FIX ME Can we get rid of rev_compl_seqs? */
  lib->weight         = (double*) malloc(INIT_LIB_SIZE*sizeof(*lib->weight));
  if (NULL == lib->names || NULL == lib->seqs || NULL == lib->weight) {
    destroy_seq_lib(lib);
    return NULL;
  }
  lib->seq_num        = 0;
  lib->storage_size   = INIT_LIB_SIZE;
  return lib;
}

/* See comments in p3_seq_lib.h */
seq_lib *
read_and_create_seq_lib(const char * filename, const char *errfrag) {
    char  *p;
    FILE *file;
    char *seq_id_plus = NULL;
    char *seq = NULL;
    size_t seq_storage_size;
    size_t seq_len;
    int status;

    seq_lib *lib = create_empty_seq_lib();
    if (NULL == lib) return NULL; /* ENOMEM */

    if (setjmp(_jmp_buf) != 0)
      return NULL; /* If we get here, there was an error in
                      p3sl_safe_malloc or p3sl_safe_realloc. */


    lib->repeat_file = (char*) p3sl_safe_malloc(strlen(filename) + 1);
    strcpy(lib->repeat_file, filename);

    if((file = fopen(lib->repeat_file,"r")) == NULL) {
        p3sl_append_new_chunk(&lib->error,
                            "Cannot open ");
        goto ERROR;
    }

    seq = (char*) p3sl_safe_malloc(P3SL_INIT_BUF_SIZE);
    seq_storage_size = P3SL_INIT_BUF_SIZE;
    seq_len = 0;
    *seq = '\0';

    /* Read in the lines from the file */
    while(1) {
      p = p3_read_line(file);

      if (NULL == p && 0 != errno) {
        /* Read error, see p3_read_line() */
        int e = errno;
        if (ENOMEM == e) {
          free(seq);
          free(seq_id_plus);
          fclose(file);
          destroy_seq_lib(lib);
          return NULL;
        }
        if (EOVERFLOW == e) {
          p3sl_append_new_chunk(&lib->error, "Line too long in ");
        } else if (EILSEQ == e) {
          p3sl_append_new_chunk(&lib->error, "NUL byte in ");
        } else {
          p3sl_append_new_chunk(&lib->error, "Error reading ");
        }
        goto ERROR;
      }

      if (NULL == p) {
        /* End of file */
        if (seq_id_plus != NULL) {
            if (seq_len == 0) {
              p3sl_append_new_chunk(&lib->error,
                                    "Empty sequence in ");
              goto ERROR;
            } else {
              status = add_seq(lib, seq, seq_id_plus, errfrag);
              if (status < 0) {
                longjmp(_jmp_buf, 1);
              }
              if (status > 0) {
                p3sl_append(&lib->error, " in ");
                goto ERROR;
              }
            }
            free(seq_id_plus);
            seq_id_plus = NULL;
        }
        break;
      }

      if ('>' == *p) {
        /* We found an id line */
        /* There are two possibilities */
        if (seq_id_plus == NULL) {
          /* 1. This is the first id line in the file,
             in which case seq_id_plus == NULL 
             (and seq_len == 0). */
          seq_id_plus = (char*) p3sl_safe_malloc(strlen(p) + 1);
          p++;  /* skip past the '>' */
          strcpy(seq_id_plus, p); 
        } else {
          /* 2. This is NOT the first id line in the
             file, in which case seq_id_plus != NULL */
          if (seq_id_plus != NULL) {
            if (seq_len == 0) {
              p3sl_append_new_chunk(&lib->error,
                                    "Empty sequence in ");
              goto ERROR;
            } else {
              status = add_seq(lib, seq, seq_id_plus, errfrag);
              if (status < 0) {
                longjmp(_jmp_buf, 1);
              }
              if (status > 0) {
                p3sl_append(&lib->error, " in ");
                goto ERROR;
              }
              /*"emtpy" the buffer */
              seq_len = 0;
              *seq = '\0';
            }
            free(seq_id_plus);
            seq_id_plus = (char*) p3sl_safe_malloc(strlen(p));
            p++;  /* skip past the '>' */
            strcpy(seq_id_plus, p); 
          }
        }
      } else {
        /* A sequence line */
        if (seq_id_plus == NULL) {
          p3sl_append_new_chunk(&lib->error,
                                    "Missing id line (expected '>') in ");
          goto ERROR;
        }
        while ( strlen(p)+ seq_len + 1 > seq_storage_size ) {
          seq_storage_size *= 2;
          seq = (char*) p3sl_safe_realloc(seq, seq_storage_size);
        }
        /* seq_len is the length of seq: append without scanning seq */
        strcpy(seq + seq_len, p);
        seq_len += strlen(p);
      }
    }

    if (lib->seq_num == 0) {
              p3sl_append_new_chunk(&lib->error, "Empty ");
        goto ERROR;
    }
      
    if (add_reverse_complements(lib)) {
      longjmp(_jmp_buf, 1);
    }

    if (file) fclose(file);
    free(seq);
    free(seq_id_plus);
    return lib;

 ERROR:
    free(seq);
    free(seq_id_plus);
    p3sl_append(&lib->error, errfrag);
    p3sl_append(&lib->error, " ");
    p3sl_append(&lib->error, lib->repeat_file);
    if (file) fclose(file);
    return lib;
}


/* 
 * Free a seq_lib and all its storage.  Silently ignore NULL p.
 */
void
destroy_seq_lib(seq_lib *p)
{
  int i;
  if (NULL == p) return;

  free(p->repeat_file);
  if (NULL != p->seqs) { 
    for(i = 0; i < p->seq_num; i++)
      if (NULL != p->seqs[i]) free(p->seqs[i]);
    free(p->seqs);
  }
  if (NULL != p->names) {
    for(i = 0; i < p->seq_num; i++)
      if (NULL != p->names[i]) free(p->names[i]);
    free(p->names);
  }
  free(p->weight);
  free(p->error.data);
  free(p->warning.data);
  free(p->rev_compl_seqs);
  free(p);
}

/* Returns 0, or -1 on ENOMEM; then the lib can only be destroyed */
static int
add_reverse_complements(seq_lib  *lib)
{
    int i, n, k;
    char **new_names, **new_seqs;
    double *new_weight;

    n = lib->seq_num;
    if (0 == n) {
      return 0;
    }
    new_names = (char**) realloc(lib->names, 2*n*sizeof(*lib->names));
    if (NULL != new_names) {
      lib->names = new_names;
    }
    new_seqs = (char**) realloc(lib->seqs, 2*n*sizeof(*lib->seqs));
    if (NULL != new_seqs) {
      lib->seqs = new_seqs;
    }
    new_weight = (double*) realloc(lib->weight, 2*n*sizeof(*lib->weight));
    if (NULL != new_weight) {
      lib->weight = new_weight;
    }
    if (NULL == new_names || NULL == new_seqs || NULL == new_weight) {
      return -1;
    }
    lib->storage_size = 2*n;
    lib->rev_compl_seqs = (char**) malloc(2*n*sizeof(*lib->seqs));
    if (NULL == lib->rev_compl_seqs) {
      return -1;
    }

    for(i=n; i<2*n; i++){
        /* If memory runs out, destroy_seq_lib() frees what is there */
        lib->names[i] = NULL;
        lib->seqs[i] = NULL;
        lib->seq_num = i + 1;
        k = strlen(lib->names[i-n]);
        lib->names[i] = (char*) malloc(k + 9);
        if (NULL == lib->names[i]) {
          return -1;
        }
        strcpy(lib->names[i], "reverse ");
        strcat(lib->names[i], lib->names[i-n]);
        lib->seqs[i] = (char*) malloc(strlen(lib->seqs[i-n]) + 1);
        if (NULL == lib->seqs[i]) {
          return -1;
        }
        p3_reverse_complement(lib->seqs[i-n], lib->seqs[i]);
        lib->weight[i] = lib->weight[i-n];
        lib->rev_compl_seqs[i-n] = lib->seqs[i];
        lib->rev_compl_seqs[i] = lib->seqs[i-n];
    }
    return 0;
}

int
seq_lib_num_seq(const seq_lib* lib) {
  if (NULL == lib) return 0;
  else return lib->seq_num;
}

char *
seq_lib_warning_data(const seq_lib *lib) {
  if (NULL == lib) return NULL;
  else return lib->warning.data;
}

static double
parse_seq_name(char *s)
{
    char *p, *q;
    double n;

    p = s;
    while( *p != '*' && *p != '\0' ) p++;
    if (*p == '\0' ) return 1;
    else {
         p++;
         n = strtod( p, &q );
         /* Written so that NaN is rejected, too */
         if (q == p || !(n >= 0.0 && n <= PR_MAX_LIBRARY_WT)) {
           return -1;
         }
         /* Only white space may follow the number: a decimal comma as
            in "*1,5" is an error, not a weight of 1 */
         while (isspace((unsigned char) *q)) {
           q++;
         }
         if (*q != '\0') {
           return -1;
         }
    }
    if (n == 0.0) {
      n = 0.0; /* turn "-0" into 0 */
    }

    return n;
}

/* 
 * Removes spaces and "end-of-line" characters
 * from the sequence, replaces all other
 * characters except A, T, G, C and IUB/IUPAC
 * codes with N.  Returns 0 if there were no such
 * replacements and the first non-ACGT, non-IUB
 * character otherwise. 
 */
static char
upcase_and_check_char(char *s)
{
    int i, j, n, m;

    j = 0; m = 0;
    n = strlen(s);
    for(i=0; i<n; i++){
      
        switch(s[i])
        {
        case 'a' : s[i-j] = 'A'; break;
        case 'g' : s[i-j] = 'G'; break;
        case 'c' : s[i-j] = 'C'; break;
        case 't' : s[i-j] = 'T'; break;
        case 'n' : s[i-j] = 'N'; break;
        case 'A' : s[i-j] = 'A'; break;
        case 'G' : s[i-j] = 'G'; break;
        case 'C' : s[i-j] = 'C'; break;
        case 'T' : s[i-j] = 'T'; break;
        case 'N' : s[i-j] = 'N'; break;

        case 'b' : case 'B': 
        case 'd' : case 'D':
        case 'h' : case 'H':
        case 'v' : case 'V':
        case 'r' : case 'R':
        case 'y' : case 'Y':
        case 'k' : case 'K':
        case 'm' : case 'M':
        case 's' : case 'S':
        case 'w' : case 'W':
          s[i-j] = toupper(s[i]); break;

        case '\n': j++;          break;
        case ' ' : j++;          break;
        case '\t': j++;          break;
        case '\r': j++;          break;
        default  : if (!m) m = s[i]; s[i-j] = 'N'; 
        }
    }
    s[n-j] = '\0';
    return m;
}

#undef INIT_LIB_SIZE
#undef PR_MAX_LIBRARY_WT

/* =========================================================== */
/* Malloc and realloc wrappers that longjmp() on failure       */
/* =========================================================== */
static void *
p3sl_safe_malloc(size_t x)
{
    void *r = malloc(x);
    if (NULL == r) longjmp(_jmp_buf, 1);
    return r;
}

static void *
p3sl_safe_realloc(void *p, size_t x)
{
    void *r = realloc(p, x);
    if (NULL == r) longjmp(_jmp_buf, 1);
    return r;
}

static void
p3sl_append_new_chunk(pr_append_str *x, const char *s)
{
  int r = pr_append_new_chunk_external(x, s);
  if (r) longjmp(_jmp_buf, 1);
}

static void
p3sl_append(pr_append_str *x, const char *s)
{
  int r = pr_append_external(x, s);
  if (r) longjmp(_jmp_buf, 1);
}
