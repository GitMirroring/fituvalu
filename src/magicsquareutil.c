/* Copyright (C) 2016, 2017 Ben Asselstine
   
   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.
   
   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
   
   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <http://www.gnu.org/licenses/>. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <pthread.h>
#include "magicsquareutil.h"

mpz_t row1;
mpz_t row2;
mpz_t row3;
mpz_t col1;
mpz_t col2;
mpz_t col3;
mpz_t diag1;
mpz_t diag2;

void
is_magic_square_init ()
{
  mpz_inits (row1, row2, row3, col1, col2, col3, diag1, diag2, NULL);
}

void
is_magic_square_fini ()
{
  mpz_clears (row1, row2, row3, col1, col2, col3, diag1, diag2, NULL);
}

int 
is_distinct (mpz_t a[3][3])
{
  int i, j, k, l;
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      for (k = 0; k < 3; k++)
        for (l = 0; l < 3; l++)
          if (mpz_cmp (a[i][j], a[k][l]) == 0 && (i != k || j != l))
            return 0;
  return 1;
}

int 
is_magic_square (mpz_t a[3][3], int distinct)
{
  mpz_add (row1, a[0][0], a[0][1]);
  mpz_add (row1, row1, a[0][2]);

  mpz_add (row2, a[1][0], a[1][1]);
  mpz_add (row2, row2, a[1][2]);
  int res = mpz_cmp (row1, row2);
  if (res)
    return 0;

  mpz_add (row3, a[2][0], a[2][1]);
  mpz_add (row3, row3, a[2][2]);
  res = mpz_cmp (row3, row2);
  if (res)
    return 0;

  mpz_add (col1, a[0][0], a[1][0]);
  mpz_add (col1, col1, a[2][0]);
  res = mpz_cmp (col1, row1);
  if (res)
    return 0;

  mpz_add (col2, a[0][1], a[1][1]);
  mpz_add (col2, col2, a[2][1]);
  res = mpz_cmp (col2, col1);
  if (res)
    return 0;

  mpz_add (col3, a[0][2], a[1][2]);
  mpz_add (col3, col3, a[2][2]);
  res = mpz_cmp (col3, col2);
  if (res)
    return 0;

  mpz_add (diag1, a[0][0], a[1][1]);
  mpz_add (diag1, diag1, a[2][2]);
  res = mpz_cmp (diag1, col3);
  if (res)
    return 0;

  mpz_add (diag2, a[0][2], a[1][1]);
  mpz_add (diag2, diag2, a[2][0]);
  res = mpz_cmp (diag2, diag1);
  if (res)
    return 0;

  if (distinct)
    return is_distinct (a);
  return 1;
}

int
read_square_from_stream (FILE *stream, mpz_t (*a)[3][3], char **line, size_t *len)
{
  char s[3];
  char delim = ',';
  s[0] = delim;
  s[1] = '\n';
  s[2] = '\0';
  int i, j;
  ssize_t read;
  for (i = 0; i < 3; i++)
    {
      for (j = 0; j < 3; j++)
        {
          if (i == 2 && j == 2)
            read = fv_getline (line, len, stream);
          else
            read = fv_getdelim (line, len, delim, stream);
          if (read == -1)
            break;
          char *end = strpbrk (*line, s);
          if (end)
            *end = '\0';
          mpz_set_str ((*a)[i][j], *line, 10);
        }
      if (read == -1)
        break;
    }
  return read;
}

int
binary_read_square_from_stream (FILE *stream, mpz_t (*a)[3][3], char **s, size_t *len)
{
  int i, j;
  ssize_t read;
  for (i = 0; i < 3; i++)
    {
      for (j = 0; j < 3; j++)
        {
          read = mpz_inp_raw ((*a)[i][j], stream);
          if (!read)
            break;
        }
      if (!read)
        break;
    }
  if (read == 0)
    read = -1;
  return read;
}

static int
read_numbers_from_stream_delim (FILE *stream, mpz_t *a, int size, char **line, size_t *len, char delim)
{
  char s[3];
  s[0] = delim;
  s[1] = '\n';
  s[2] = '\0';
  int i;
  ssize_t read = 0;
  for (i = 0; i < size; i++)
    {
      if (i == size - 1)
        read = fv_getline (line, len, stream);
      else
        read = fv_getdelim (line, len, delim, stream);
      if (read == -1)
        break;
      char *end = strpbrk (*line, s);
      if (end)
        *end = '\0';
      mpz_set_str (a[i], *line, 10);
    }
  return read;
}

int
read_tabbed_numbers_from_stream (FILE *stream, mpz_t *a, int size, char **line, size_t *len)
{
  return read_numbers_from_stream_delim (stream, a, size, line, len, '\t');
}

int
read_numbers_from_stream (FILE *stream, mpz_t *a, int size, char **line, size_t *len)
{
  return read_numbers_from_stream_delim (stream, a, size, line, len, ',');
}

int
binary_read_numbers_from_stream (FILE *stream, mpz_t *a, int size, char **line, size_t *len)
{
  int i;
  ssize_t read = 0;
  for (i = 0; i < size; i++)
    {
      read = mpz_inp_raw (a[i], stream);
      if (!read)
        break;
    }
  if (!read)
    read = -1;
  return read;
}

int
read_one_number_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return read_numbers_from_stream (stream, a, 1, line, len);
}

int
binary_read_one_number_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return binary_read_numbers_from_stream (stream, a, 1, line, len);
}

int
read_two_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return read_numbers_from_stream (stream, a, 2, line, len);
}

int
binary_read_two_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return binary_read_numbers_from_stream (stream, a, 2, line, len);
}

int
read_three_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return read_numbers_from_stream (stream, a, 3, line, len);
}

int
binary_read_three_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return binary_read_numbers_from_stream (stream, a, 3, line, len);
}

int
read_four_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return read_numbers_from_stream (stream, a, 4, line, len);
}

int
binary_read_four_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return binary_read_numbers_from_stream (stream, a, 4, line, len);
}

int
read_nine_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return read_numbers_from_stream (stream, a, 9, line, len);
}

int
binary_read_nine_numbers_from_stream (FILE *stream, mpz_t *a, char **line, size_t *len)
{
  return binary_read_numbers_from_stream (stream, a, 9, line, len);
}

int
count_squares (mpz_t a[3][3])
{
  int i, j;
  int count = 0;
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      if (mpz_perfect_square_p (a[i][j]))
        count++;
  return count;
}

void
small_read_square_and_run (FILE *stream, void (*iterfunc)(unsigned long long, unsigned long long, unsigned long long, void (*)(unsigned long long*, unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), void *), void (*checkfunc)(unsigned long long *, unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), unsigned long long start, unsigned long long finish, void *data)
{
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  unsigned long long i;
  char *end = NULL;
  while (1)
    {
      read = fv_getline (&line, &len, stream);
      if (read == -1)
        break;
      end = NULL;
      i = strtoull (line, &end, 10);
      iterfunc (i, start, finish, checkfunc, data);
    }
  free (line);
  return;
}

void
read_square_and_run (FILE *stream, void (*iterfunc)(mpz_t, mpz_t, mpz_t, unsigned long long, void (*)(mpz_t *, mpz_t, mpz_t, mpz_t, mpz_t, void*), void *), void (*checkfunc)(mpz_t *, mpz_t, mpz_t, mpz_t, mpz_t, void*), mpz_t start, mpz_t finish, unsigned long long incr, void *out)
{
  mpz_t i;
  mpz_init (i);
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  while (1)
    {
      read = fv_getline (&line, &len, stream);
      if (read == -1)
        break;
      char *end = strchr (line, '\n');
      if (end)
        *end = '\0';
      mpz_set_str (i, line, 10);
      iterfunc (i, start, finish, incr, checkfunc, out);
    }
  mpz_clear (i);
  free (line);
  return;
}

void
binary_read_square_and_run (FILE *stream, void (*iterfunc)(mpz_t, mpz_t, mpz_t, unsigned long long, void (*)(mpz_t *, mpz_t, mpz_t, mpz_t, mpz_t, void*), void *), void (*checkfunc)(mpz_t *, mpz_t, mpz_t, mpz_t, mpz_t, void*), mpz_t start, mpz_t finish, unsigned long long incr, void *data)
{
  mpz_t i;
  mpz_init (i);
  ssize_t read;
  while (1)
    {
      read = mpz_inp_raw (i, stream);
      if (!read)
        break;
      iterfunc (i, start, finish, incr, checkfunc, data);
    }
  mpz_clear (i);
  return;
}

int
small_is_square (long long num)
{
  if (num < 0)
    return 0;
   long double root = sqrtl (num);
   if ((long long)root * (long long)root == num)
     return 1;
   return 0;
}

void
small_loop_and_run (void (*iterfunc)(unsigned long long, unsigned long long, unsigned long long, void (*)(unsigned long long *, unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), void *), void (*checkfunc)(unsigned long long *, unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), unsigned long long start, unsigned long long finish, void *data)
{
  unsigned long long root, lastroot, i;
  for (i = start; i < finish; i++)
    {
      if (small_is_square (i))
        {
          iterfunc (i, start, finish, checkfunc, data);
          root = sqrtl (i);
          lastroot = sqrtl (finish);
          do
            {
              i += root;
              i += root;
              i++;
              iterfunc (i, start, finish, checkfunc, data);
              root++;
            }
          while (root < lastroot);
          break;
        }
    }
}

void
loop_and_run (void (*iterfunc)(mpz_t, mpz_t, mpz_t, unsigned long long, void (*)(mpz_t*, mpz_t, mpz_t, mpz_t, mpz_t, void *), void *), void (*checkfunc)(mpz_t *, mpz_t, mpz_t, mpz_t, mpz_t, void *), mpz_t start, mpz_t finish, unsigned long long incr, void *data)
{
  mpz_t i, j, k, root, lastroot;
  mpz_inits (i, j, k, root, lastroot, NULL);
  for (mpz_set (i, start); mpz_cmp (i, finish) < 0; mpz_add_ui (i, i, 1))
    {
      if (mpz_perfect_square_p (i))
        {
          iterfunc (i, start, finish, incr, checkfunc, data);
          mpz_sqrt (root, i);
          mpz_sqrt (lastroot, finish);
          do
            {
              mpz_add (i, i, root);
              mpz_add (i, i, root);
              mpz_add_ui (i, i, 1);
              iterfunc (i, start, finish, incr, checkfunc, data);
              mpz_add_ui (root, root, 1);
            }
          while (mpz_cmp (root, lastroot) < 0);
          break;
        }
    }
  mpz_clears (i, j, k, root, lastroot, NULL);
}

static void
dump_num_to_stream (mpz_t *i, FILE *out)
{
  char *buf = malloc (mpz_sizeinbase (*i, 10) + 2);
  mpz_get_str (buf, 10, *i);
  fprintf (out, "%s", buf);
  free (buf);
}

void
disp_record (mpz_t *vec, int size, FILE *out)
{
  for (int i = 0; i < size; i++)
    {
      dump_num_to_stream (&vec[i], out);
      fprintf (out, ", ");
    }
  fprintf (out, "\n");
  fflush (out);
}

void
disp_binary_record (mpz_t *vec, int size, FILE *out)
{
  for (int i = 0; i < size; i++)
    mpz_out_raw (out, vec[i]);
  fflush (out);
}
void
display_three_record (mpz_t *progression, FILE *out)
{
  disp_record (progression, 3, out);
}

void
display_four_record (mpz_t *progression, FILE *out)
{
  disp_record (progression, 4, out);
  fflush (out);
}

void
display_binary_four_record (mpz_t *progression, FILE *out)
{
  disp_binary_record (progression, 4, out);
}

void
display_three_record_with_root (mpz_t *progression, mpz_t *root, FILE *out)
{
  for (int i = 0; i < 3; i++)
    {
      dump_num_to_stream (&progression[i], out);
      fprintf (out, ", ");
    }
  if (mpz_cmp_ui (*root, 0) != 0)
    {
      dump_num_to_stream (root, out);
      fprintf (out, ", ");
    }
  fprintf (out, "\n");
  fflush (out);
}

void
display_binary_three_record (mpz_t *progression, FILE *out)
{
  disp_binary_record (progression, 3, out);
}

void
display_binary_three_record_with_root (mpz_t *progression, mpz_t *root, FILE *out)
{
  for (int i = 0; i < 3; i++)
    mpz_out_raw (out, progression[i]);
  if (mpz_cmp_ui (*root, 0) != 0)
    mpz_out_raw (out, *root);
  fflush (out);
}

void
display_nine_record (mpz_t *progression, FILE *out)
{
  disp_record (progression, 9, out);
  fflush (out);
}

void
display_binary_two_record (mpz_t *one, mpz_t *two, FILE *out)
{
  mpz_out_raw (out, *one);
  mpz_out_raw (out, *two);
  fflush (out);
}

void
display_two_record (mpz_t *one, mpz_t *two, FILE *out)
{
  dump_num_to_stream (one, out);
  fprintf (out, ", ");
  dump_num_to_stream (two, out);
  fprintf (out, "\n");
  fflush (out);
}

void
display_binary_nine_record (mpz_t *progression, FILE *out)
{
  disp_binary_record (progression, 9, out);
}

void
display_square_record (mpz_t s[3][3], FILE *out)
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      {
        dump_num_to_stream (&s[i][j], out);
        fprintf (out, ", ");
      }
  fprintf (out, "\n");
  fflush (out);
}

void
display_binary_square_record (mpz_t s[3][3], FILE *out)
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_out_raw (out, s[i][j]);
  fflush (out);
}

static void
small_seq (unsigned long long int m, unsigned long long int n, int finish, void *data, void (*search)(unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), unsigned long long _m2, unsigned long long _n2)
{
  search (m, n, _m2, _n2, data);
  unsigned long long int s = m + n;
  if (s < finish)
    {
      unsigned long long int m2 = s;
      unsigned long long int n2 = m;
      if ((n2 & 1) == 0)
        small_seq (m2, n2, finish, data, search, _m2, _n2);
      else
        {
          s = m2 + n2;
          if (s < finish)
            {
              small_seq (s, m2, finish, data, search, _m2, _n2);
              small_seq (s, n2, finish, data, search, _m2, _n2);
            }
        }
      n2 = n;
      if ((n2 & 1) == 0)
        small_seq (m2, n2, finish, data, search, _m2, _n2);
      else
        {
          s = m2 + n2;
          if (s < finish)
            {
              small_seq (s, m2, finish, data, search, _m2, _n2);
              small_seq (s, n2, finish, data, search, _m2, _n2);
            }
        }
    }
}

int
small_morgenstern_search (unsigned long long max, FILE *in, void (*search) (unsigned long long, unsigned long long, unsigned long long, unsigned long long, void *), void *data)
{
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  unsigned long long m, n;
  char *end = NULL;
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in);
      if (read == -1)
        break;
      end = NULL;
      m = strtoull (line, &end, 10);
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      end = NULL;
      n = strtoull (line, &end, 10);
      small_seq (2, 1, max, data, search, m, n);
    }
  if (line)
    free (line);
  return 0;
}

int
reduce_three_square_progression (mpz_t *progression)
{
  int reduced = 0;
  //progression must already be sorted
  //and all 3 numbers must be perfect squares
  mpz_t gcd;
  mpz_init (gcd);
  mpz_set (gcd, progression[0]);
  mpz_gcd (gcd, gcd, progression[1]);
  mpz_gcd (gcd, gcd, progression[2]);
  if (mpz_cmp_ui (gcd, 1) > 0)
    {
      mpz_t d;
      mpz_init (d);
      int squares_retained = 1;
      for (int i = 0; i < 3; i++)
        {
          mpz_cdiv_q (d, progression[i], gcd);
          if (!mpz_perfect_square_p (d) &&
              mpz_perfect_square_p (progression[i]))
            {
              squares_retained = 0;
              break;
            }
        }
      mpz_clear (d);
      if (squares_retained)
        {
          reduced = 1;
          for (int i = 0; i < 3; i++)
            mpz_cdiv_q (progression[i], progression[i], gcd);
        }
    }
  mpz_clear (gcd);
  return reduced;
}

static void
_dual_inner (FILE *in, mpz_t m, mpz_t n, void (*search)(mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), void *data, void *pt)
{
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  mpz_t r, s;
  mpz_inits (r, s, NULL);
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      mpz_set_str (r, line, 10);
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      mpz_set_str (s, line, 10);
      search (m, n, r, s, data, pt);
    }
  mpz_clears (r, s, NULL);
  if (line)
    free (line);
}

static void
_dual_inner_int (FILE *in, unsigned long m, unsigned long n, void (*search_int)(unsigned long, unsigned long, unsigned long, unsigned long, void *, void *), void *data, void *pt)
{
  ssize_t read;
  char *line = NULL, *end = NULL;
  size_t len = 0;
  unsigned long r, s;
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      end = NULL;
      r = strtoul (line, &end, 10);
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      end = NULL;
      s = strtoul (line, &end, 10);
      search_int (m, n, r, s, data, pt);
    }
  if (line)
    free (line);
}


void
morgenstern_search_dual (FILE *in1, FILE *in2, void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), int threads, void* (*init)(), void (*destroy)(void*),void *data)
{
  //in2 is rewindable, in1 is not.
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  mpz_t m, n;
  mpz_inits (m, n, NULL);
  void *pt = NULL;
  if (init)
    pt = init ();
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in1);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      mpz_set_str (m, line, 10);
      read = fv_getline (&line, &len, in1);
      if (read == -1)
        break;
      mpz_set_str (n, line, 10);
      rewind (in2);
      _dual_inner (in2, m, n, search, data, pt);
    }
  if (pt && destroy)
    destroy (pt);
  mpz_clears (m, n, NULL);
  if (line)
    free (line);
  return;
}

void
morgenstern_search_dual_int (FILE *in1, FILE *in2, void (*search_int) (unsigned long, unsigned long, unsigned long, unsigned long, void *, void *), int threads, void* (*init)(), void (*destroy)(void*),void *data)
{
  //in2 is rewindable, in1 is not.
  ssize_t read;
  char *line = NULL, *end = NULL;
  size_t len = 0;
  void *pt = NULL;
  unsigned long m, n;
  if (init)
    pt = init ();
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in1);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      end = NULL;
      m = strtoul (line, &end, 10);
      read = fv_getline (&line, &len, in1);
      if (read == -1)
        break;
      end = NULL;
      n = strtoul (line, &end, 10);
      rewind (in2);
      _dual_inner_int (in2, m, n, search_int, data, pt);
    }
  if (pt && destroy)
    destroy (pt);
  if (line)
    free (line);
  return;
}

static void
_dual_binary_inner (FILE *in, mpz_t m, mpz_t n, void (*search)(mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), void *data, void *pt)
{
  ssize_t read;
  mpz_t r, s;
  mpz_inits (r, s, NULL);
  while (1)
    {
      read = mpz_inp_raw (r, in);
      if (!read)
        break;
      read = mpz_inp_raw (s, in);
      if (!read)
        break;
      search (m, n, r, s, data, pt);
    }
  mpz_clears (r, s, NULL);
  return;
}

void
morgenstern_search_dual_binary (FILE *in1, FILE *in2, void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), int threads, void* (*init)(), void (*destroy)(void*),void *data)
{
  ssize_t read;
  mpz_t m, n;
  mpz_inits (m, n, NULL);
  void *pt = NULL;
  if (init)
    pt = init ();
  while (1)
    {
      read = mpz_inp_raw (m, in1);
      if (!read)
        break;
      read = mpz_inp_raw (n, in1);
      if (!read)
        break;
      rewind (in2);
      _dual_binary_inner (in2, m, n, search, data, pt);
    }
  if (pt && destroy)
    destroy (pt);
  mpz_clears (m, n, NULL);
  return;
}

void
display_textual_number (mpz_t *i, FILE *out)
{
  dump_num_to_stream (i, out);
  fprintf (out, "\n");
  fflush (out);
}

void
display_textual_number_no_newline (mpz_t i, FILE *out)
{
  char *buf = malloc (mpz_sizeinbase (i, 10) + 2);
  mpz_get_str (buf, 10, i);
  fprintf (out, "%s", buf);
  free (buf);
  fflush (out);
}

void
display_binary_number (mpz_t *i, FILE *out)
{
  mpz_out_raw (out, *i);
  fflush (out);
}

int
fv_getline (char **line, size_t *len, FILE *stream)
{
  ssize_t read;
  while (1)
    {
      read = getline (line, len, stream);
      if (read == -1)
        break;
      if ((*line)[0] == '#')
        continue;
      break;
    }
  return read;
}

int
fv_getdelim (char **line, size_t *len, int delim, FILE *stream)
{
  ssize_t read;
  while (1)
    {
      read = getdelim (line, len, delim, stream);
      if (read == -1)
        break;
      if ((*line)[0] == '#')
        {
          if (strchr (*line, '\n'))
            {
              /* crapola, we're in a special case here.
               * we've sucked in a comment and gone clear over
               * a number to the next comma. */
              char *nl = strrchr (*line, '\n');
              nl++;
              if (nl[0] == '#')
                {
                  read = getline (line, len, stream);
                  continue;
                }
              memcpy (*line, nl, strlen (nl) + 1);
              break;
            }
          else
            {
              read = getline (line, len, stream);
              if (read == -1)
                break;
            }
          continue;
        }
      break;
    }
  return read;
}

static void
get_lowest (mpz_t a[3][3], mpz_t *low)
{
  mpz_t i;
  mpz_set_si (*low, -1);
  mpz_init (i);

  int j, k;
  for (j = 0; j < 3; j++)
    for (k = 0; k < 3; k++)
      {
        if (mpz_sgn (a[j][k]) > 0 &&
            (mpz_cmp (a[j][k], *low) < 0 || mpz_cmp_si (*low, -1) == 0))
          mpz_set (*low, a[j][k]);
      }
  if (mpz_sgn (*low) < 0)
    mpz_abs (*low, *low);
  mpz_clear (i);
}

void
reduce_square (mpz_t a[3][3])
{
  int j, k;
  mpz_t low, gcd;
  mpz_inits (low, gcd, NULL);
  get_lowest (a, &low);
  mpz_set (gcd, low);
  for (j = 0; j < 3; j++)
    for (k = 0; k < 3; k++)
      {
        if (mpz_cmp (a[j][k], low) == 0)
          continue;
        mpz_gcd (gcd, gcd, a[j][k]);
      }

  //printf("gcd is ");
    //display_textual_number (&gcd, stdout);
  if (mpz_cmp_ui (gcd, 1) > 0)
    {
      int squares_retained = 1;
      mpz_t root, d;
      mpz_inits (root, d, NULL);
      mpz_sqrt (root, gcd);
      mpz_mul (gcd, root, root);
      while (1)
        {
          squares_retained = 1;
          for (j = 0; j < 3; j++)
            {
              for (k = 0; k < 3; k++)
                {
                  mpz_mod (d, a[j][k], gcd);
                  if (mpz_cmp_ui (d, 0) != 0)
                    {
                      squares_retained = 0;
                      break;
                    }
                  mpz_cdiv_q (d, a[j][k], gcd);
                  if (mpz_perfect_square_p (a[j][k]))
                    {
                      if (!mpz_perfect_square_p (d))
                        {
                          squares_retained = 0;
                          break;
                        }
                    }
                }
              if (squares_retained == 0)
                break;
            }
          if (squares_retained)
            break;
          if (mpz_cmp_ui (gcd, 1) == 0)
            break;
          mpz_sub_ui (root, root, 1);
          mpz_sub (gcd, gcd, root);
          mpz_sub (gcd, gcd, root);
          mpz_sub_ui (gcd, gcd, 1);
        }
      mpz_clears (root, d, NULL);


      if (squares_retained)
        {
          for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
              mpz_cdiv_q (a[j][k], a[j][k], gcd);
        }
    }
  mpz_clears (low, gcd, NULL);
}

struct irec
{
  unsigned long mn[2];
};

struct rec
{
  mpz_t mn[2];
};

static void
load_mn_binary (FILE *in, struct rec **recs, int *numrecs)
{
  ssize_t read;
  mpz_t m, n;
  mpz_inits (m, n, NULL);
  while (1)
    {
      read = mpz_inp_raw (m, in);
      if (!read)
        break;
      read = mpz_inp_raw (n, in);
      if (!read)
        break;
      *recs = realloc (*recs, (*numrecs + 1) * sizeof (struct rec));
      mpz_init_set ((*recs)[*numrecs].mn[0], m);
      mpz_init_set ((*recs)[*numrecs].mn[1], n);
      (*numrecs)++;
    }
  mpz_clears (m, n, NULL);
}

static void
load_mn (FILE *in, struct rec **recs, int *numrecs)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t m, n;
  mpz_inits (m, n, NULL);
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      mpz_set_str (m, line, 10);
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      mpz_set_str (n, line, 10);
      *recs = realloc (*recs, (*numrecs + 1) * sizeof (struct rec));
      mpz_init_set ((*recs)[*numrecs].mn[0], m);
      mpz_init_set ((*recs)[*numrecs].mn[1], n);
      (*numrecs)++;
    }
  if (line)
    free (line);
  mpz_clears (m, n, NULL);
}

static void
load_mn_int (FILE *in, struct irec **recs, int *numrecs)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  unsigned long m, n;
  char *end = NULL;
  while (1)
    {
      read = fv_getdelim (&line, &len, ',', in);
      if (read == -1)
        break;
      char *comma = strchr (line, ',');
      if (comma)
        *comma = '\0';
      end = NULL;
      m = strtoul (line, &end, 10);
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      end = NULL;
      n = strtoul (line, &end, 10);
      *recs = realloc (*recs, (*numrecs + 1) * sizeof (struct irec));
      (*recs)[*numrecs].mn[0] = m;
      (*recs)[*numrecs].mn[1] = n;

      (*numrecs)++;
    }
  if (line)
    free (line);
}

struct thread_idata_t
{
  FILE *in;
  struct irec *in2recs;
  int num_in2recs;
  void (*search_int) (unsigned long, unsigned long, unsigned long, unsigned long, void *, void *);
  void *data;
  pthread_mutex_t *read_lock;
  void *pt;
};

static void
run_threads_int (FILE *in1, struct irec *in2recs, int num_in2recs, void (*search_int) (unsigned long, unsigned long, unsigned long, unsigned long, void *, void *), void *data, int num_threads, void* (*func)(void*), void* (*init)(), void (*destroy)(void*))
{
  int retval;
  pthread_mutex_t read_lock;
  pthread_mutex_init (&read_lock, NULL);
  pthread_t threads[num_threads];
  struct thread_idata_t param[num_threads];
  for (int i = 0; i < num_threads; i++)
    {
      param[i].in = in1;
      param[i].in2recs = in2recs;
      param[i].num_in2recs = num_in2recs;
      param[i].search_int = search_int;
      param[i].data = data;
      param[i].read_lock = &read_lock;
      if (init)
	 param[i].pt = init();
      else
         param[i].pt = NULL;
      if ((retval = pthread_create (&threads[i], NULL, func, &param[i])))
        {
          fprintf (stderr, "can't create a thread!\n");
          return;
        }
    }
  for (int i = 0; i < num_threads; i++)
    pthread_join (threads[i], NULL);
  for (int i = 0; i < num_threads; i++)
    {
      if (param[i].pt && destroy)
        destroy (param[i].pt);
    }
}

struct thread_data_t
{
  FILE *in;
  struct rec *in2recs;
  int num_in2recs;
  void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *);
  void *data;
  pthread_mutex_t *read_lock;
  void *pt;
};

static void
run_threads (FILE *in1, struct rec *in2recs, int num_in2recs, void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), void *data, int num_threads, void* (*func)(void*), void* (*init)(), void (*destroy)(void*))
{
  int retval;
  pthread_mutex_t read_lock;
  pthread_mutex_init (&read_lock, NULL);
  pthread_t threads[num_threads];
  struct thread_data_t param[num_threads];
  for (int i = 0; i < num_threads; i++)
    {
      param[i].in = in1;
      param[i].in2recs = in2recs;
      param[i].num_in2recs = num_in2recs;
      param[i].search = search;
      param[i].data = data;
      param[i].read_lock = &read_lock;
      if (init)
	 param[i].pt = init();
      else
         param[i].pt = NULL;
      if ((retval = pthread_create (&threads[i], NULL, func, &param[i])))
        {
          fprintf (stderr, "can't create a thread!\n");
          return;
        }
    }
  for (int i = 0; i < num_threads; i++)
    pthread_join (threads[i], NULL);
  for (int i = 0; i < num_threads; i++)
    {
      if (param[i].pt && destroy)
        destroy (param[i].pt);
    }
}

static void*
_morgenstern_search_dual_binary_mem (void *arg)
{
  struct thread_data_t *param = (struct thread_data_t *) arg;

  FILE *in = param->in;
  struct rec *in2recs = param->in2recs;
  int num_in2recs = param->num_in2recs;
  void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *) = param->search;
  void *data = param->data;
  void *pt = param->pt;
  /*
   **
   ***
   ****
   *****
   ******
   */
  unsigned long long i;
  ssize_t read;
  while (1)
    {
      pthread_mutex_lock (param->read_lock);
      read = fread (&i, sizeof (i), 1, in);
      pthread_mutex_unlock (param->read_lock);
      if (!read)
        break;
      if (i >= num_in2recs)
        continue;
      for (unsigned long long j = 0; j < i; j++)
        search (in2recs[i].mn[0], in2recs[i].mn[1],
                in2recs[j].mn[0], in2recs[j].mn[1], data, pt);
    }

  return NULL;
}

void
morgenstern_search_dual_binary_mem (FILE *in1, FILE *in2, void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), int threads, void* (*init)(), void (*destroy)(void*), void *data)
{
  struct rec *in2recs = NULL;
  int num_in2recs = 0;
  load_mn_binary (in2, &in2recs, &num_in2recs);
  run_threads (in1, in2recs, num_in2recs, search, data, threads,
               _morgenstern_search_dual_binary_mem, init, destroy);

  for (int i = 0; i < num_in2recs; i++)
    {
      mpz_clear (in2recs[i].mn[0]);
      mpz_clear (in2recs[i].mn[1]);
    }
  free (in2recs);
}

static void*
_morgenstern_search_dual_mem (void *arg)
{
  struct thread_data_t *param = (struct thread_data_t *) arg;

  FILE *in = param->in;
  struct rec *in2recs = param->in2recs;
  int num_in2recs = param->num_in2recs;
  void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *) = param->search;
  void *data = param->data;
  void *pt = param->pt;
    /*
     **
     ***
     ****
     *****
     ******
     */
  unsigned long long i;
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  char *end = NULL;
  char *limit_str = getenv ("FV_REC_LOW_LIMIT");
  mpz_t low_limit;
  mpz_init (low_limit);
  if (limit_str)
    mpz_set_str (low_limit, limit_str, 10);
  while (1)
    {
      pthread_mutex_lock (param->read_lock);
      read = fv_getline (&line, &len, in);
      pthread_mutex_unlock (param->read_lock);
      if (read == -1)
        break;
      i = strtoull (line, &end, 10);
      if (i >= num_in2recs)
        continue;
      for (unsigned long long j = 0; j < i; j++)
        {
          if (limit_str)
            {
              int nope = 1;
              if (mpz_cmp (in2recs[i].mn[0], low_limit) > 0 ||
                  mpz_cmp (in2recs[i].mn[1], low_limit) > 0 ||
                  mpz_cmp (in2recs[j].mn[1], low_limit) > 0 ||
                  mpz_cmp (in2recs[j].mn[1], low_limit) > 0)
                nope = 0;
              if (nope)
                continue;
            }

            search (in2recs[j].mn[0], in2recs[j].mn[1],
                    in2recs[i].mn[0], in2recs[i].mn[1], data, pt);
            search (in2recs[i].mn[0], in2recs[i].mn[1],
                    in2recs[j].mn[0], in2recs[j].mn[1], data, pt);
        }
    }

  mpz_clear (low_limit);
  //clean up
  if (line)
    free (line);

  return NULL;
}

static void*
_morgenstern_search_dual_mem_int (void *arg)
{
  struct thread_idata_t *param = (struct thread_idata_t *) arg;

  FILE *in = param->in;
  struct irec *in2recs = param->in2recs;
  int num_in2recs = param->num_in2recs;
  void (*search_int) (unsigned long, unsigned long, unsigned long, unsigned long, void *, void *) = param->search_int;
  void *data = param->data;
  void *pt = param->pt;
    /*
     **
     ***
     ****
     *****
     ******
     */
  unsigned long i;
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  char *end = NULL;
  char *limit_str = getenv ("FV_REC_LOW_LIMIT");
  unsigned long low_limit;
  if (limit_str)
    low_limit = strtoul (limit_str, &end, 10);
  while (1)
    {
      pthread_mutex_lock (param->read_lock);
      read = fv_getline (&line, &len, in);
      pthread_mutex_unlock (param->read_lock);
      if (read == -1)
        break;
      i = strtoul (line, &end, 10);
      if (i >= num_in2recs)
        continue;
      for (unsigned long j = 0; j < i; j++)
        {
          if (limit_str)
            {
              int nope = 1;
              if (in2recs[i].mn[0] > low_limit ||
                  in2recs[i].mn[1] > low_limit ||
                  in2recs[j].mn[1] > low_limit ||
                  in2recs[j].mn[1] > low_limit)
                nope = 0;
              if (nope)
                continue;
            }

            search_int (in2recs[j].mn[0], in2recs[j].mn[1],
                        in2recs[i].mn[0], in2recs[i].mn[1], data, pt);
            search_int (in2recs[i].mn[0], in2recs[i].mn[1],
                        in2recs[j].mn[0], in2recs[j].mn[1], data, pt);
        }
    }

  //clean up
  if (line)
    free (line);

  return NULL;
}

void
morgenstern_search_dual_mem (FILE *in1, FILE *in2, void (*search) (mpz_t, mpz_t, mpz_t, mpz_t, void *, void *), int num_threads, void* (*init)(), void (*destroy)(void*), void *data)
{
  struct rec *in2recs = NULL;
  int num_in2recs = 0;
  load_mn (in2, &in2recs, &num_in2recs);
  run_threads (in1, in2recs, num_in2recs, search, data, num_threads,
               _morgenstern_search_dual_mem, init, destroy);

  for (int i = 0; i < num_in2recs; i++)
    {
      mpz_clear (in2recs[i].mn[0]);
      mpz_clear (in2recs[i].mn[1]);
    }
  free (in2recs);
}

void
morgenstern_search_dual_mem_int (FILE *in1, FILE *in2, void (*search_int) (unsigned long, unsigned long, unsigned long, unsigned long, void *, void *), int num_threads, void* (*init)(), void (*destroy)(void*), void *data)
{
  struct irec *in2recs = NULL;
  int num_in2recs = 0;
  load_mn_int (in2, &in2recs, &num_in2recs);
  run_threads_int (in1, in2recs, num_in2recs, search_int, data, num_threads,
               _morgenstern_search_dual_mem_int, init, destroy);

  free (in2recs);
}

void
display_threesq (mpz_t a, mpz_t b, mpz_t c, FILE *out)
{
  display_textual_number_no_newline (a, out);
  fprintf (out, ", ");
  display_textual_number_no_newline (b, out);
  fprintf (out, ", ");
  display_textual_number_no_newline (c, out);
  fprintf (out, "\n");
}

void
binary_display_threesq (mpz_t a, mpz_t b, mpz_t c, FILE *out)
{
  mpz_out_raw (out, a);
  mpz_out_raw (out, b);
  mpz_out_raw (out, c);
  fflush (out);
}

void
generate_progression_kahn_kwong (mpz_t *progression, int high)
{
  //https://www.fq.math.ca/Papers1/43-2/paper43-2-1.pdf
  int sign1 = 1, sign2 = 1, sign3 = 1, sign4 = 1;
  if (high)
    {
      sign1 = -1; sign2 = 1; sign3 = -1; sign4 = 1;
    }
  mpz_t threea, threeb, twoa, fourb, r1, r2, r3, a, b;
  mpz_inits (threea, threeb, twoa, fourb, a, b, NULL);
  mpz_inits (r1, r2, r3, NULL);
  mpz_sqrt (r1, progression[0]);
  mpz_sqrt (r2, progression[1]);
  mpz_sqrt (r3, progression[2]);
  if (sign1 > 0)
    mpz_abs (b, r2);
  else
    mpz_neg (b, r2);
  mpz_mul_ui (threeb, b, 3);
  if (sign2 > 0)
    mpz_abs (a, r1);
  else
    mpz_neg (a, r1);
  mpz_mul_ui (twoa, a, 2);
  if (sign3 > 0)
    mpz_abs (b, r2);
  else
    mpz_neg (b, r2);
  mpz_mul_ui (fourb, b, 4);
  if (sign4 > 0)
    mpz_abs (a, r1);
  else
    mpz_neg (a, r1);
  mpz_mul_ui (threea, a, 3);
  mpz_set (progression[0], r3);
  mpz_sub (progression[1], threeb, twoa);
  mpz_sub (progression[2], fourb, threea);
  mpz_mul (progression[0], progression[0], progression[0]);
  mpz_mul (progression[1], progression[1], progression[1]);
  mpz_mul (progression[2], progression[2], progression[2]);
  mpz_clears (threea, threeb, twoa, fourb, a, b, NULL);
  mpz_clears (r1, r2, r3, NULL);
}

void
rotate_square (mpz_t (*result)[3][3])
{
  //rotates left
  int i, j;
  mpz_t a[3][3];
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_init (a[i][j]);

  mpz_set (a[0][0],(*result)[0][0]);
  mpz_set (a[0][1],(*result)[0][1]);
  mpz_set (a[0][2],(*result)[0][2]);
  mpz_set (a[1][0],(*result)[1][0]);
  mpz_set (a[1][1],(*result)[1][1]);
  mpz_set (a[1][2],(*result)[1][2]);
  mpz_set (a[2][0],(*result)[2][0]);
  mpz_set (a[2][1],(*result)[2][1]);
  mpz_set (a[2][2],(*result)[2][2]);
  mpz_set ((*result)[0][0], a[0][2]);
  mpz_set ((*result)[0][1], a[1][2]);
  mpz_set ((*result)[0][2], a[2][2]);
  mpz_set ((*result)[1][0], a[0][1]);
  mpz_set ((*result)[1][1], a[1][1]);
  mpz_set ((*result)[1][2], a[2][1]);
  mpz_set ((*result)[2][0], a[0][0]);
  mpz_set ((*result)[2][1], a[1][0]);
  mpz_set ((*result)[2][2], a[2][0]);
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_clear (a[i][j]);
}

void
flip_square_horizontally (mpz_t (*result)[3][3])
{
  int i, j;
  mpz_t a[3][3];
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_init (a[i][j]);
  mpz_set (a[0][0], (*result)[0][2]);
  mpz_set (a[0][1], (*result)[0][1]);
  mpz_set (a[0][2], (*result)[0][0]);
  mpz_set (a[1][0], (*result)[1][2]);
  mpz_set (a[1][1], (*result)[1][1]);
  mpz_set (a[1][2], (*result)[1][0]);
  mpz_set (a[2][0], (*result)[2][2]);
  mpz_set (a[2][1], (*result)[2][1]);
  mpz_set (a[2][2], (*result)[2][0]);
  mpz_set ((*result)[0][0], a[0][0]);
  mpz_set ((*result)[0][1], a[0][1]);
  mpz_set ((*result)[0][2], a[0][2]);
  mpz_set ((*result)[1][0], a[1][0]);
  mpz_set ((*result)[1][1], a[1][1]);
  mpz_set ((*result)[1][2], a[1][2]);
  mpz_set ((*result)[2][0], a[2][0]);
  mpz_set ((*result)[2][1], a[2][1]);
  mpz_set ((*result)[2][2], a[2][2]);
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_clear (a[i][j]);
}

void
flip_square_vertically (mpz_t (*result)[3][3])
{
  int i, j;
  mpz_t a[3][3];
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_init (a[i][j]);
  mpz_set (a[0][0], (*result)[2][0]);
  mpz_set (a[0][1], (*result)[2][1]);
  mpz_set (a[0][2], (*result)[2][2]);
  mpz_set (a[1][0], (*result)[1][0]);
  mpz_set (a[1][1], (*result)[1][1]);
  mpz_set (a[1][2], (*result)[1][2]);
  mpz_set (a[2][0], (*result)[0][0]);
  mpz_set (a[2][1], (*result)[0][1]);
  mpz_set (a[2][2], (*result)[0][2]);
  mpz_set ((*result)[0][0], a[0][0]);
  mpz_set ((*result)[0][1], a[0][1]);
  mpz_set ((*result)[0][2], a[0][2]);
  mpz_set ((*result)[1][0], a[1][0]);
  mpz_set ((*result)[1][1], a[1][1]);
  mpz_set ((*result)[1][2], a[1][2]);
  mpz_set ((*result)[2][0], a[2][0]);
  mpz_set ((*result)[2][1], a[2][1]);
  mpz_set ((*result)[2][2], a[2][2]);
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_clear (a[i][j]);
}

void
search_61_3sq (mpz_t *progression, mpz_t twodistance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void*, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, sum, p;
  mpz_inits (i, iroot, j, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, twodistance) > 0)
        break;

      mpz_add (j, twodistance, i);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_add (sum, progression[0], progression[1]);
          mpz_add (sum, sum, progression[2]);

          mpz_set ((*s)[2][0], progression[0]);
          mpz_set ((*s)[1][1], progression[1]);
          mpz_set ((*s)[0][2], progression[2]);
          mpz_set ((*s)[1][2], b[0]);
          mpz_set ((*s)[2][1], b[1]);

          mpz_add (p, (*s)[2][1], (*s)[1][1]);
          mpz_sub ((*s)[0][1], sum, p);

          mpz_add (p, (*s)[0][2], (*s)[1][2]);
          mpz_sub ((*s)[2][2], sum, p);

          mpz_add (p, (*s)[1][1], (*s)[1][2]);
          mpz_sub ((*s)[1][0], sum, p);

          mpz_add (p, (*s)[0][1], (*s)[0][2]);
          mpz_sub ((*s)[0][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[0][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[2][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][0]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[0][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][0]) != 0 &&
                      mpz_cmp ((*s)[2][0], (*s)[2][1]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, sum, p, NULL);
}

void
search_64_3sq (mpz_t *progression, mpz_t distance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, sum, p;
  mpz_inits (i, iroot, j, sum, p, NULL);
  mpz_set (i, progression[2]);
  mpz_sqrt (iroot, i);

  mpz_sub_ui (iroot, iroot, 1);
  mpz_sub (i, i, iroot);
  mpz_sub (i, i, iroot);
  mpz_sub_ui (i, i, 1);

  while (1)
    {
      mpz_sub (j, i, distance);
      if (mpz_cmp_ui (j, 0) < 0)
        break;
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);

          mpz_add (sum, b[0], b[1]);
          mpz_sub ((*s)[2][0], b[1], distance);
          mpz_add (sum, sum, (*s)[2][0]);

          mpz_set ((*s)[1][2], progression[0]);
          mpz_set ((*s)[0][0], progression[1]);
          mpz_set ((*s)[2][1], progression[2]);
          mpz_set ((*s)[0][2], b[0]);
          mpz_set ((*s)[1][1], b[1]);

          mpz_add (p, (*s)[0][0], (*s)[0][2]);
          mpz_sub ((*s)[0][1], sum, p);

          mpz_add (p, (*s)[0][2], (*s)[1][2]);
          mpz_sub ((*s)[2][2], sum, p);

          mpz_add (p, (*s)[1][1], (*s)[1][2]);
          mpz_sub ((*s)[1][0], sum, p);

          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[2][0]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][1]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[2][2]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[1][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[1][2]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
    }
  mpz_clears (i, iroot, j, sum, p, NULL);
}

void
search_65_3sq (mpz_t *progression, mpz_t distance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, limit, sum, p;
  mpz_inits (i, iroot, j, limit, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  mpz_mul_ui (limit, progression[1], 2);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_add (j, distance, i);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_add (sum, progression[0], progression[1]);
          mpz_add (sum, sum, progression[2]);

          mpz_set ((*s)[0][1], progression[2]);
          mpz_set ((*s)[1][1], progression[1]);
          mpz_set ((*s)[2][1], progression[0]);
          mpz_set ((*s)[0][2], b[0]);
          mpz_set ((*s)[2][2], b[1]);

          mpz_add (p, (*s)[0][2], (*s)[2][2]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[0][1], (*s)[0][2]);
          mpz_sub ((*s)[0][0], sum, p);

          mpz_add (p, (*s)[1][1], (*s)[1][2]);
          mpz_sub ((*s)[1][0], sum, p);

          mpz_add (p, (*s)[2][1], (*s)[2][2]);
          mpz_sub ((*s)[2][0], sum, p);

          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[1][2]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][0]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][0]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[2][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][0]) != 0 &&
                      mpz_cmp ((*s)[1][1], (*s)[0][2]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, limit, sum, p, NULL);
  return;
}

void
search_67_3sq (mpz_t *progression, mpz_t distance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, sum, p;
  mpz_inits (i, iroot, j, sum, p, NULL);
  mpz_set (i, progression[0]);
  mpz_sqrt (iroot, i);

  mpz_sub_ui (iroot, iroot, 1);
  mpz_sub (i, i, iroot);
  mpz_sub (i, i, iroot);
  mpz_sub_ui (i, i, 1);

  while (1)
    {

      mpz_sub (j, i, distance);
      if (mpz_cmp_ui (j, 0) < 0)
        break;
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_add (sum, progression[0], progression[1]);
          mpz_add (sum, sum, progression[2]);

          mpz_set ((*s)[0][0], progression[0]);
          mpz_set ((*s)[1][1], progression[1]);
          mpz_set ((*s)[2][2], progression[2]);
          mpz_set ((*s)[0][1], b[0]);
          mpz_set ((*s)[2][0], b[1]);

          mpz_add (p, (*s)[0][1], (*s)[1][1]);
          mpz_sub ((*s)[2][1], sum, p);

          mpz_add (p, (*s)[0][0], (*s)[0][1]);
          mpz_sub ((*s)[0][2], sum, p);

          mpz_add (p, (*s)[0][2], (*s)[2][2]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[0][0], (*s)[2][0]);
          mpz_sub ((*s)[1][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[2][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][2]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[1][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                func (data, s);
            }
          else
            func (data, s);
        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
    }
  mpz_clears (i, iroot, j, sum, p, NULL);
}

void
search_68_3sq (mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, diff, sum, p;
  mpz_inits (i, iroot, j, diff, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, progression[0]) > 0)
        break;

      mpz_sub (diff, progression[0], i);
      mpz_add (j, progression[0], diff);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);

          mpz_add (sum, progression[0], progression[1]);
          mpz_add (sum, sum, progression[2]);

          mpz_set ((*s)[0][2], progression[0]);
          mpz_set ((*s)[1][1], progression[1]);
          mpz_set ((*s)[2][0], progression[2]);
          mpz_set ((*s)[1][0], b[0]);
          mpz_set ((*s)[2][1], b[1]);

          mpz_add (p, (*s)[2][0], (*s)[2][1]);
          mpz_sub ((*s)[2][2], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[1][1]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[1][1], (*s)[2][1]);
          mpz_sub ((*s)[0][1], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[2][0]);
          mpz_sub ((*s)[0][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[2][2]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[1][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[0][1]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[0][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][0]) != 0 &&
                      mpz_cmp ((*s)[0][1], (*s)[0][2]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, diff, sum, p, NULL);
}

void
search_69_3sq (mpz_t *progression, mpz_t distance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  int found = 0;
  mpz_t i, iroot, j, limit, sum, p;
  mpz_inits (i, iroot, j, limit, sum, p, NULL);
  mpz_mul_ui (i, distance, 8);
  mpz_sqrt (iroot, i);
  mpz_mul (i, iroot, iroot);

  mpz_mul_ui (limit, distance, 1);

  while (1)
    {
      if (mpz_cmp (i, limit) < 0)
        break;

      mpz_sub (j, i, distance);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_set ((*s)[0][1], progression[0]);
          mpz_set ((*s)[2][2], progression[1]);
          mpz_set ((*s)[1][0], progression[2]);
          mpz_set ((*s)[2][1], b[0]);
          mpz_set ((*s)[0][0], b[1]);

          mpz_sub (p, (*s)[2][2], (*s)[0][0]);
          mpz_cdiv_q_ui (p, p, 2);
          mpz_add ((*s)[1][1], (*s)[0][0], p);

          mpz_add (sum, (*s)[0][0], (*s)[1][1]);
          mpz_add (sum, sum, (*s)[2][2]);


          mpz_add (p, (*s)[0][0], (*s)[0][1]);
          mpz_sub ((*s)[0][2], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[1][1]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[1][1], (*s)[0][2]);
          mpz_sub ((*s)[2][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[1][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][2]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[2][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][0]) != 0 &&
                      mpz_cmp ((*s)[2][1], (*s)[2][2]) != 0)
                    {
                      mpz_t col;
                      mpz_init (col);
                      mpz_add (col, (*s)[0][0], (*s)[1][0]);
                      mpz_add (col, col, (*s)[2][0]);
                      if (mpz_cmp (sum, col) == 0)
                        func (data, s);
                      mpz_clear (col);
                    }
                }
            }
          else
            func (data, s);
        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
    }
  mpz_clears (i, iroot, j, limit, sum, p, NULL);
}

void
search_610_3sq (mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, diff, k, sum, p;
  mpz_inits (i, iroot, j, diff, k, sum, p, NULL);
  mpz_set (i, progression[0]);
  mpz_sqrt (iroot, i);
  mpz_add (i, i, iroot);
  mpz_add (i, i, iroot);
  mpz_add_ui (i, i, 1);
  mpz_add_ui (iroot, iroot, 1);

  while (1)
    {
      mpz_sub (diff, i, progression[0]);
      mpz_add (j, diff, i);
      
      //okay how do we check if we're done?
      mpz_sub (diff, i, progression[1]);
      if (mpz_cmp (diff, progression[1]) > 0)
        break;

      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_set ((*s)[2][1], progression[0]);
          mpz_set ((*s)[1][1], progression[1]);
          mpz_set ((*s)[0][1], progression[2]);
          mpz_set ((*s)[0][2], b[0]);
          mpz_set ((*s)[1][0], b[1]);

          mpz_add (sum, (*s)[0][1], (*s)[1][1]);
          mpz_add (sum, sum, (*s)[2][1]);

          mpz_add (p, (*s)[0][1], (*s)[0][2]);
          mpz_sub ((*s)[0][0], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[1][1]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[0][2], (*s)[1][1]);
          mpz_sub ((*s)[2][0], sum, p);

          mpz_add (p, (*s)[0][0], (*s)[1][1]);
          mpz_sub ((*s)[2][2], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[0][0]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[1][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[2][0]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[2][2]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][2]) != 0 &&
                      mpz_cmp ((*s)[2][0], (*s)[2][1]) != 0 &&
                      mpz_cmp ((*s)[1][1], (*s)[1][0]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, diff, k, sum, p, NULL);
}

void
search_612_3sq (mpz_t *progression, mpz_t twodistance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, sum, p;
  mpz_inits (i, iroot, j, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, twodistance) > 0)
        break;

      mpz_add (j, twodistance, i);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_set ((*s)[1][0], progression[0]);
          mpz_set ((*s)[0][2], progression[1]);
          mpz_set ((*s)[2][1], progression[2]);
          mpz_set ((*s)[0][1], b[0]);
          mpz_set ((*s)[1][2], b[1]);

          mpz_sub (p, (*s)[2][1], (*s)[0][1]);
          mpz_cdiv_q_ui (sum, p, 2);
          mpz_add ((*s)[1][1], (*s)[0][1], sum);

          mpz_add (sum, (*s)[0][1], (*s)[1][1]);
          mpz_add (sum, sum, (*s)[2][1]);

          mpz_add (p, (*s)[0][2], (*s)[1][2]);
          mpz_sub ((*s)[2][2], sum, p);

          mpz_add (p, (*s)[2][2], (*s)[2][1]);
          mpz_sub ((*s)[2][0], sum, p);

          mpz_add (p, (*s)[0][1], (*s)[0][2]);
          mpz_sub ((*s)[0][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[1][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[2][2]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[2][0]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[0][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][2]) != 0 &&
                      mpz_cmp ((*s)[1][1], (*s)[2][2]) != 0 &&
                      mpz_cmp ((*s)[1][1], (*s)[1][0]) != 0)
                    {
                      mpz_add (p, (*s)[0][0], (*s)[1][1]);
                      mpz_add (p, p, (*s)[2][2]);
                      if (mpz_cmp (p, sum) == 0)
                        func (data, s);
                    }
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, sum, p, NULL);
}

void
search_615_3sq (mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, diff, max, sum, p;
  mpz_inits (i, iroot, j, diff, max, sum, p, NULL);
  mpz_set (i, progression[0]);
  mpz_sqrt (iroot, i);
  mpz_mul (i, iroot, iroot);

  //iterate i once
  mpz_add (i, i, iroot);
  mpz_add (i, i, iroot);
  mpz_add_ui (i, i, 1);
  mpz_add_ui (iroot, iroot, 1);

  mpz_cdiv_q_ui (max, progression[2], 2);

  while (1)
    {
      mpz_sub (diff, i, progression[0]);
      mpz_add (j, i, diff);
      if (mpz_cmp (i, max) > 0)
        break;
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_set ((*s)[1][0], progression[0]);
          mpz_set ((*s)[2][2], progression[1]);
          mpz_set ((*s)[0][1], progression[2]);
          mpz_set ((*s)[0][2], b[0]);
          mpz_set ((*s)[2][1], b[1]);

          mpz_sub (p, (*s)[2][1], (*s)[0][1]);
          mpz_cdiv_q_ui (sum, p, 2);
          mpz_add ((*s)[1][1], (*s)[0][1], sum);

          mpz_add (sum, (*s)[0][1], (*s)[1][1]);
          mpz_add (sum, sum, (*s)[2][1]);

          mpz_add (p, (*s)[0][1], (*s)[0][2]);
          mpz_sub ((*s)[0][0], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[1][1]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[2][1], (*s)[2][2]);
          mpz_sub ((*s)[2][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[1][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][0]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][2]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[2][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[2][1], (*s)[2][2]) != 0 &&
                      mpz_cmp ((*s)[1][1], (*s)[0][1]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, diff, max, sum, p, NULL);
}

void
search_616_3sq (mpz_t *progression, mpz_t twodistance, mpz_t *b, mpz_t (*s)[3][3], int check, void (*func)(void *, mpz_t (*)[3][3]), void *data)
{
  mpz_t i, iroot, j, sum, p;
  mpz_inits (i, iroot, j, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, twodistance) > 0)
        break;

      mpz_add (j, twodistance, i);
      if (mpz_perfect_square_p (j))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], j);
          mpz_set ((*s)[2][1], progression[0]);
          mpz_set ((*s)[0][2], progression[1]);
          mpz_set ((*s)[1][0], progression[2]);
          mpz_set ((*s)[0][0], b[0]);
          mpz_set ((*s)[2][2], b[1]);

          mpz_sub (p, (*s)[2][2], (*s)[0][0]);
          mpz_cdiv_q_ui (sum, p, 2);
          mpz_add ((*s)[1][1], (*s)[0][0], sum);

          mpz_add (sum, (*s)[0][0], (*s)[1][1]);
          mpz_add (sum, sum, (*s)[2][2]);

          mpz_add (p, (*s)[2][1], (*s)[1][1]);
          mpz_sub ((*s)[0][1], sum, p);

          mpz_add (p, (*s)[1][0], (*s)[1][1]);
          mpz_sub ((*s)[1][2], sum, p);

          mpz_add (p, (*s)[2][1], (*s)[2][2]);
          mpz_sub ((*s)[2][0], sum, p);
          if (check)
            {
              int show = 0;
              if (mpz_perfect_square_p ((*s)[1][1]))
                show = 1;
              else
                {
                  if (mpz_perfect_square_p ((*s)[0][1]))
                    show = 1;
                  else
                    {
                      if (mpz_perfect_square_p ((*s)[1][2]))
                        show = 1;
                      else
                        {
                          if (mpz_perfect_square_p ((*s)[2][0]))
                            show = 1;
                        }
                    }
                }
              if (show)
                {
                  if (mpz_cmp ((*s)[1][1], (*s)[0][2]) != 0 &&
                      mpz_cmp ((*s)[0][0], (*s)[0][1]) != 0)
                    func (data, s);
                }
            }
          else
            func (data, s);
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, sum, p, NULL);
}

void
magic_square_get_lowest_number (mpz_t a[3][3], mpz_t *low)
{
  mpz_set_si (*low, -1);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      if (mpz_cmp (a[i][j], *low) < 0 || mpz_cmp_si (*low, -1) == 0)
        mpz_set (*low, a[i][j]);
}

void
magic_square_get_largest_number (mpz_t a[3][3], mpz_t *m)
{
  mpz_set_ui (*m, 0);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      if (mpz_cmp (a[i][j], *m) > 0)
        mpz_set (*m, a[i][j]);
}

void
magic_square_get_magic_number (mpz_t a[3][3], mpz_t *m)
{
  mpz_set_ui (*m, 0);
  mpz_add (*m, a[0][0], a[1][1]);
  mpz_add (*m, *m, a[2][2]);
}

static void
convert_mpf_text (char *buf, FILE *out)
{
  char *s = strdup (buf);
  //-0.225072074826084296873e-1
  if (buf[0] == '-')
    fprintf (out, "-");
  char *e = strchr (s, 'e');
  char *dot = strchr (s, '.');
  if (e && dot)
    {
      dot++;
      char *ptr = dot;
      *e = '\0';
      e++;
      int numzeroes = atoi (e);
      if (numzeroes > 0)
        {
          for (int i = 0; i < numzeroes; i++)
            {
              fprintf (out, "%c", *ptr);
              ptr++;
            }
          fprintf (out, ".%s", ptr);
        }
      else if (numzeroes < 0)
        {
          numzeroes *= -1;
          fprintf (out, "0.");
          for (int i = 0; i < numzeroes; i++)
            fprintf (out, "0");
          fprintf (out, "%s", ptr);
        }
      else
        {
          fprintf (out, "0.%s", ptr);
        }
    }
  else
    fprintf (out, "%s", s);
  free (s);
}

void
display_floating_point_number (mpf_t num, FILE *out)
{
  char *buf = NULL;
  size_t sizbuf = 0;
  FILE *mem = open_memstream (&buf, &sizbuf);
  mpf_out_str (mem, 10, 0, num);
  fclose (mem);
  convert_mpf_text (buf, out);
  free (buf);
}

