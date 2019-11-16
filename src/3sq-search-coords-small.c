/* Copyright (C) 2019 Ben Asselstine
   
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
#include <math.h>
#include <argp.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <gmp.h>
#include <pthread.h>
#include "magicsquareutil.h"

  
#define OPT_GENERATE -644

pthread_mutex_t read_lock = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t display_lock = PTHREAD_MUTEX_INITIALIZER;

struct fv_app_3sq_search_coords_t
{
  unsigned long long int max_floor;
  FILE *infile;
  int numargs;
  FILE *out;
  void (*display_square) (long long int s[3][3], FILE *out);
  int (*read_tuple) (FILE *, unsigned long long int *, char **, size_t *);
  int threads;
  int generate[2][8];
  int do_dist;
  int do_two_dist;
  long double min;
  long double max;
  int step;
  int offset;
};

struct thread_data_t
{
  void *data;
};

static void
display_square_rec (long long int s[3][3], FILE *out)
{
  fprintf (out,
           "%lld, %lld, %lld, "
           "%lld, %lld, %lld, "
           "%lld, %lld, %lld,\n",
           s[0][0], s[0][1], s[0][2],
           s[1][0], s[1][1], s[1][2],
           s[2][0], s[2][1], s[2][2]);
  fflush (out);
}

static int
read_numbers (FILE *stream, unsigned long long int *a, char **line, size_t *len)
{
  int size = 3;
  char delim = ',';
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
      end = NULL;
      a[i] = strtoull (*line, &end, 10);
    }
  return read;
}

static void
run_threads (void *data, int num_threads, void* (*func)(void*))
{
  int retval;
  pthread_t threads[num_threads];
  struct thread_data_t param[num_threads];
  for (int i = 0; i < num_threads; i++)
    {
      param[i].data = data;
      //run process_record
      if ((retval = pthread_create (&threads[i], NULL, func, &param[i])))
        {
          fprintf (stderr, "can't create a thread!\n");
          return;
        }
    }
  for (int i = 0; i < num_threads; i++)
    pthread_join (threads[i], NULL);
}

void
dump_square (void *data, long long int (*s)[3][3])
{
  struct fv_app_3sq_search_coords_t *app = (struct fv_app_3sq_search_coords_t *) data;
  pthread_mutex_lock (&display_lock);
  app->display_square (*s, app->out);
  pthread_mutex_unlock (&display_lock);
}

static void
search (struct fv_app_3sq_search_coords_t *app, unsigned long long int *progression, unsigned long long int high, unsigned long long int low, long long int distance, unsigned long long int  *b, long long int (*s)[3][3], void (*func)(struct fv_app_3sq_search_coords_t *, unsigned long long int *, long long int , unsigned long long int *, long long int (*)[3][3]))
{
  long long int i, iroot, j;
  i = high;
  iroot = sqrtl (i);
  i = iroot * iroot;

  iroot = iroot - 1;
  i = i - iroot;
  i = i - iroot;
  i = i - 1;

  if (app->offset)
    {
      for (int q = 0; q < app->offset; q++)
        {
          iroot = iroot - 1;
          i = i - iroot;
          i = i - iroot;
          i = i - 1;
        }
    }

  while (1)
    {
      j = i - distance;
      if (j < low || i == 0)
        break;

      if (small_is_square (j))
        {
          b[0] = i;
          b[1] = j;

          //fill
          func (app, progression, distance, b, s);
        }
      for (int q = 0; q < app->step; q++)
        {
          iroot = iroot - 1;
          i = i - iroot;
          i = i - iroot;
          i = i - 1;
        }
    }
}

static void
layout (int ar[5][2], unsigned long long int *progression, unsigned long long int *b, long long int (*s)[3][3])
{
  (*s)[ar[0][0]][ar[0][1]] = progression[0];
  (*s)[ar[1][0]][ar[1][1]] = progression[1];
  (*s)[ar[2][0]][ar[2][1]] = progression[2];
  (*s)[ar[3][0]][ar[3][1]] = b[0];
  (*s)[ar[4][0]][ar[4][1]] = b[1];
}

static int
check_squares (int xr[4][2], long long int (*s)[3][3])
{
  int found = 0;
  for (int i = 0; i < 4; i++)
    {
      if (small_is_square ((*s)[xr[i][0]][xr[i][1]]))
        {
          found = 1;
          break;
        }
    }
  return found;
}

static void
solve_d1c1 (long long int (*s)[3][3])
{
  unsigned long long int sum;
  sum = (*s)[1][0] + (*s)[1][1];
  sum = sum + (*s)[1][2];

  (*s)[0][0] = sum - (*s)[1][0];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][0];

  (*s)[0][2] = sum - (*s)[1][2];
  (*s)[0][2] = (*s)[0][2] - (*s)[2][2];

  (*s)[0][1] = sum - (*s)[0][0];
  (*s)[0][1] = (*s)[0][1] - (*s)[0][2];

  (*s)[2][1] = sum - (*s)[2][0];
  (*s)[2][1] = (*s)[2][1] - (*s)[2][2];
}

static void
solve_d1c2 (long long int (*s)[3][3])
{
  return solve_d1c1 (s);
}

static void
solve_d1c3 (long long int (*s)[3][3], unsigned long long int *sum)
{
  long long int s2 = (*s)[1][2] - (*s)[1][0];
  s2 /= 2;
  (*s)[1][1] = (*s)[1][0] + s2;
  *sum = (*s)[1][0] + (*s)[1][1];
  *sum = *sum + (*s)[1][2];

  (*s)[0][0] = *sum - (*s)[1][0];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][0];

  (*s)[0][1] = *sum - (*s)[1][1];
  (*s)[0][1] = (*s)[0][1] - (*s)[2][1];

  (*s)[2][2] = *sum - (*s)[1][2];
  (*s)[2][2] =(*s)[2][2] - (*s)[0][2];
}

static void
solve_d1c4 (long long int (*s)[3][3], unsigned long long int *sum)
{
  solve_d1c3 (s, sum);
}

static void
solve_d1c5 (long long int (*s)[3][3], unsigned long long int *sum)
{
  *sum = (*s)[1][1] * 3;

  (*s)[0][0] = *sum - (*s)[1][1];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][2];

  (*s)[2][0] = *sum - (*s)[1][0];
  (*s)[2][0] = (*s)[2][0] - (*s)[0][0];

  (*s)[0][1] = *sum - (*s)[1][1];
  (*s)[0][1] = (*s)[0][1] - (*s)[2][1];

  (*s)[1][2] = *sum - (*s)[1][1];
  (*s)[1][2] = (*s)[1][2] - (*s)[1][0];
}

static void
solve_d1c6 (long long int (*s)[3][3], unsigned long long int *sum)
{
  return solve_d1c5 (s, sum);
}

static void
solve_d1c7 (long long int (*s)[3][3], unsigned long long int *sum)
{
  *sum = (*s)[2][0] + (*s)[1][1];
  *sum = *sum + (*s)[0][2];

  (*s)[0][0] = *sum - (*s)[1][1];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][2];

  (*s)[0][1] = *sum - (*s)[0][0];
  (*s)[0][1] = (*s)[0][1] - (*s)[0][2];

  (*s)[2][1] = *sum - (*s)[1][1];
  (*s)[2][1] = (*s)[2][1] - (*s)[0][1];

  (*s)[1][2] = *sum - (*s)[1][1];
  (*s)[1][2] = (*s)[1][2] - (*s)[1][0];
}

static void
solve_d1c8 (long long int (*s)[3][3], unsigned long long int *sum)
{
  return solve_d1c7 (s, sum);
}

static void
solve_d2c1 (long long int (*s)[3][3], unsigned long long int *sum)
{
  *sum = (*s)[2][0] + (*s)[1][1];
  *sum = *sum + (*s)[0][2];

  (*s)[0][1] = *sum - (*s)[1][1];
  (*s)[0][1] = (*s)[0][1] - (*s)[2][1];

  (*s)[0][0] = *sum - (*s)[0][1];
  (*s)[0][0] = (*s)[0][0] - (*s)[0][2];

  (*s)[1][0] = *sum - (*s)[1][1];
  (*s)[1][0] = (*s)[1][0] - (*s)[1][2];

  (*s)[2][2] = *sum - (*s)[1][1];
  (*s)[2][2] = (*s)[2][2] - (*s)[0][0];
}

static void
solve_d2c2 (long long int (*s)[3][3], unsigned long long int *sum)
{
  return solve_d2c1 (s, sum);
}

static void
solve_d2c3 (long long int (*s)[3][3], unsigned long long int *sum)
{
  long long int s2 = (*s)[1][2] - (*s)[1][0];
  s2 /= 2;
  (*s)[1][1] = (*s)[1][0] + s2;

  *sum = (*s)[0][1] + (*s)[1][1];
  *sum = *sum + (*s)[2][1];

  (*s)[0][0] = *sum - (*s)[1][1];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][2];

  (*s)[0][2] = *sum - (*s)[0][1];
  (*s)[0][2] = (*s)[0][2] - (*s)[0][0];

  (*s)[2][0] = *sum - (*s)[1][0];
  (*s)[2][0] = (*s)[2][0] - (*s)[0][0];
}

static void
solve_d2c4 (long long int (*s)[3][3], unsigned long long int *sum)
{
  return solve_d2c3 (s, sum);
}

static void
solve_d2c5 (long long int (*s)[3][3], unsigned long long int *sum)
{
  long long int s2 = (*s)[0][2] - (*s)[2][0];
  s2 /= 2;
  (*s)[1][1] = (*s)[2][0] + s2;

  *sum = (*s)[2][0] + (*s)[1][1];
  *sum = *sum + (*s)[0][2];

  (*s)[0][0] = *sum - (*s)[1][0];
  (*s)[0][0] = (*s)[0][0] - (*s)[2][0];

  (*s)[2][1] = *sum - (*s)[1][1];
  (*s)[2][1] = (*s)[2][1] - (*s)[0][1];

  (*s)[1][2] = *sum - (*s)[0][2];
  (*s)[1][2] = (*s)[1][2] - (*s)[2][2];
}

static void
solve_d2c6 (long long int (*s)[3][3], unsigned long long int *sum)
{
  solve_d2c5 (s, sum);
}

static int
valid_d1c1 (long long int (*s)[3][3])
{
  int valid = 1;
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[1][1] == (*s)[0][2])
    valid = 0;
  return valid;
}

static int
valid_d1c2 (long long int (*s)[3][3])
{
  return valid_d1c1 (s);
}

static int
valid_d1c3 (long long int (*s)[3][3], unsigned long long int sum)
{
  if ((*s)[1][1] == (*s)[0][2] ||
      (*s)[0][2] == (*s)[1][2])
    return 0;
  unsigned long long int sum2;
  sum2 = (*s)[0][0] + (*s)[0][1];
  sum2 = sum2 + (*s)[0][2];
  int match = sum == sum2;
  return match;
}

static int
valid_d1c4 (long long int (*s)[3][3], unsigned long long int sum)
{
  if ((*s)[1][1] == (*s)[0][2] ||
      (*s)[0][2] == (*s)[1][2])
    return 0;
  unsigned long long int sum2;
  sum2 = (*s)[0][0] + (*s)[1][1];
  sum2 = sum2 + (*s)[2][2];
  int match = sum == sum2;
  return match;
}

static int
valid_d1c5 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][2] ||
      (*s)[1][1] == (*s)[0][1])
    return 0;
  return 1;
}

static int
valid_d1c6 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][2] ||
      (*s)[1][1] == (*s)[0][1])
    return 0;
  return 1;
}

static int
valid_d1c7 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[1][1] == (*s)[1][0])
    return 0;
  return 1;
}

static int
valid_d1c8 (long long int (*s)[3][3])
{
  return valid_d1c7 (s);
}

static int
valid_d2c1 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[0][0] == (*s)[0][1] ||
      (*s)[0][1] == (*s)[0][2])
    return 0;
  return 1;
}

static int
valid_d2c2 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[0][2] == (*s)[1][2])
    return 0;
  return 1;
}

static int
valid_d2c3 (long long int (*s)[3][3], unsigned long long int sum1)
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[1][1] == (*s)[1][2] ||
      (*s)[1][1] == (*s)[0][1])
    return 0;
  unsigned long long int sum2;
  sum2 = (*s)[2][0] + (*s)[1][1];
  sum2 = sum2 + (*s)[0][2];
  int match = sum1 == sum2;
  if (!match)
    return 0;
  return 1;
}

static int
valid_d2c4 (long long int (*s)[3][3], unsigned long long int sum1)
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[1][1] == (*s)[0][1] ||
      (*s)[1][1] == (*s)[1][0])
    return 0;
  unsigned long long int sum2;
  sum2 = (*s)[2][0] + (*s)[1][1];
  sum2 = sum2 + (*s)[0][2];
  int match = sum1 == sum2;
  if (!match)
    return 0;
  return 1;
}

static int
valid_d2c5 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[0][2] == (*s)[1][2])
    return 0;
  return 1;
}

static int
valid_d2c6 (long long int (*s)[3][3])
{
  if ((*s)[1][1] == (*s)[0][0] ||
      (*s)[0][1] == (*s)[0][2])
    return 0;
  return 1;
}

static void
fill_distdown (struct fv_app_3sq_search_coords_t *app, unsigned long long int *progression, long long int dist, unsigned long long int *b, long long int (*s)[3][3])
{
  unsigned long long int sum;
  if (app->generate[0][0])
    {
      //ar are the ordering of the layout of cells,
      //  e.g.  the progression[3], and b[2]
      //xr are the cells that get calculated, and checked for squareness.
      int ar[5][2] = {{1,0}, {1,1}, {1,2}, {2,0}, {2,2}};
      int xr[4][2] = {{0,0}, {0,1}, {0,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d1c1 (s);

      if (valid_d1c1 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][1])
    {
      int ar[5][2] = {{1,2}, {1,1}, {1,0}, {2,2}, {2,0}};
      int xr[4][2] = {{0,0}, {0,1}, {0,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d1c2 (s);

      if (valid_d1c2 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][2])
    {
      int ar[5][2] = {{1,0}, {0,2}, {2,1}, {1,2}, {2,0}};
      int xr[4][2] = {{0,0}, {0,1}, {1,1}, {2,2}};
      layout (ar, progression, b, s);
      solve_d1c3 (s, &sum);

      if (valid_d1c3 (s, sum))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][3])
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {2,0}, {1,2}};
      int xr[4][2] = {{0,0}, {0,1}, {1,1}, {2,2}};
      layout (ar, progression, b, s);
      solve_d1c4 (s, &sum);

      if (valid_d1c4 (s, sum))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][4])
    {
      int ar[5][2] = {{1,0}, {0,2}, {2,1}, {1,1}, {2,2}};
      int xr[4][2] = {{0,0}, {0,1}, {1,2}, {2,0}};
      layout (ar, progression, b, s);
      solve_d1c5 (s, &sum);

      if (valid_d1c5 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][5])
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {2,2}, {1,1}};
      int xr[4][2] = {{0,0}, {0,1}, {1,2}, {2,0}};
      layout (ar, progression, b, s);
      solve_d1c6 (s, &sum);

      if (valid_d1c6 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][6])
    {
      int ar[5][2] = {{0,2}, {1,1}, {2,0}, {2,2}, {1,0}};
      int xr[4][2] = {{0,0}, {0,1}, {1,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d1c7 (s, &sum);

      if (valid_d1c7 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[0][7])
    {
      int ar[5][2] = {{2,0}, {1,1}, {0,2}, {1,0}, {2,2}};
      int xr[4][2] = {{0,0}, {0,1}, {1,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d1c8 (s, &sum);

      if (valid_d1c8 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }

}

static void
fill_twodistdown (struct fv_app_3sq_search_coords_t *app, unsigned long long int *progression, long long int dist, unsigned long long int *b, long long int (*s)[3][3])
{
  unsigned long long int sum;
  if (app->generate[1][0])
    {
      int ar[5][2] = {{0,2}, {1,1}, {2,0}, {1,2}, {2,1}};
      int xr[4][2] = {{0,0}, {0,1}, {1,0}, {2,2}};
      layout (ar, progression, b, s);
      solve_d2c1 (s, &sum);

      if (valid_d2c1 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[1][1])
    {
      int ar[5][2] = {{2,0}, {1,1}, {0,2}, {2,1}, {1,2}};
      int xr[4][2] = {{0,0}, {0,1}, {1,0}, {2,2}};
      layout (ar, progression, b, s);
      solve_d2c2 (s, &sum);

      if (valid_d2c2 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[1][2])
    {
      int ar[5][2] = {{0,1}, {2,2}, {1,0}, {2,1}, {1,2}};
      int xr[4][2] = {{0,0}, {0,2}, {1,1}, {2,0}};
      layout (ar, progression, b, s);
      solve_d2c3 (s, &sum);

      if (valid_d2c3 (s, sum))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[1][3])
    {
      int ar[5][2] = {{1,0}, {2,2}, {0,1}, {1,2}, {2,1}};
      int xr[4][2] = {{0,0}, {0,2}, {1,1}, {2,0}};
      layout (ar, progression, b, s);
      solve_d2c4 (s, &sum);

      if (valid_d2c4 (s, sum))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[1][4])
    {
      int ar[5][2] = {{0,1}, {2,2}, {1,0}, {0,2}, {2,0}};
      int xr[4][2] = {{0,0}, {1,1}, {1,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d2c5 (s, &sum);

      if (valid_d2c5 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
  if (app->generate[1][5])
    {
      int ar[5][2] = {{1,0}, {2,2}, {0,1}, {2,0}, {0,2}};
      int xr[4][2] = {{0,0}, {1,1}, {1,2}, {2,1}};
      layout (ar, progression, b, s);
      solve_d2c6 (s, &sum);

      if (valid_d2c6 (s))
        {
          if (check_squares (xr, s))
            dump_square (app, s);
        }
    }
}

static void
apply_percent (long double percent, unsigned long long int *high, long long int distance)
{
  unsigned long long int distance2;
  distance2 = distance * distance;

  long double n = distance2;
  long double r = n / percent;
  *high = r;
}

static void
handle_progression (struct fv_app_3sq_search_coords_t *app, unsigned long long int *progression, long long int diff, unsigned long long int *b, long long int (*s)[3][3])
{

  unsigned long long int high, low, twodiff;
  high = diff * diff;
  low = 0;
  if (app->max != 1.0)
    {
      apply_percent (app->max, &high, diff);
      if (high < app->max_floor)
        high = app->max_floor;
    }

  if (app->min != 0.0)
    apply_percent (app->min, &low, diff);
  if (app->do_dist)
    search (app, progression, high, low, diff, b, s, fill_distdown);

  twodiff = diff + diff;
  if (app->do_two_dist)
    search (app, progression, high, low, twodiff, b, s, fill_twodistdown);

  return;
}

static void*
process_record (void *arg)
{
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_3sq_search_coords_t *app =
    (struct fv_app_3sq_search_coords_t *) param->data;
  unsigned long long int progression[3], b[2];
  long long int s[3][3], d;

  memset (s, 0, sizeof (s));
  char *line = NULL;
  size_t len = 0;
  while (1)
    {
      //go get the next record to work on
      pthread_mutex_lock (&read_lock);
      if (app->read_tuple (app->infile, progression, &line, &len) == -1)
        {
          pthread_mutex_unlock (&read_lock);
          break;
        }

      pthread_mutex_unlock (&read_lock);

      d = progression[1] - progression[0];
      if (d > 0)
        handle_progression (app, progression, d, b, &s);
    }
  free (line);

  return NULL;
}

int
fituvalu_3sq_search_coords (struct fv_app_3sq_search_coords_t *app)
{
  run_threads (app, app->threads, process_record);
  return 0;
}

static struct argp_option
options[] =
{
  { "threads", 't', "NUM", 0, "Spread the work across NUM threads"},
  { "generate", OPT_GENERATE, "TYPE[,TYPE]", 0, "Only search for magic squares of the given TYPEs"},
  { "min", 'm', "PERC", OPTION_HIDDEN, "Set minimum search bounds (Default 0)"},
  { "max", 'x', "PERC", 0, "Set maximum search bounds (Default 100)"},
  { "floor", 'f', "NUM", OPTION_HIDDEN, "Don't allow max to go below NUM"},
  { "step", 'S', "NUM", OPTION_HIDDEN, "do every NUM squares instead of 1"},
  { "offset", 'O', "NUM", OPTION_HIDDEN, "start at NUM squares ahead of the beginning"},
  { "show", 's', "TYPE", 0, "Display the layout of TYPE"},
  { 0 }
};

static int
parse_generation_string (struct argp_state *state, char *str)
{
  struct fv_app_3sq_search_coords_t *app = (struct fv_app_3sq_search_coords_t *) state->input;
  char *line = NULL;
  size_t len = 0;
  ssize_t nread;
  /* mixing it up by using fmemopen */
  FILE *fp = fmemopen (str, strlen (str) + 1, "r");
  while ((nread = getdelim (&line, &len, ',', fp)) != -1)
    {
      size_t n = strspn (" \t", line);
      char *s = strdup (&line[n]);
      if (s[strlen (s) - 1] == ',')
        s[strlen (s) - 1] = '\0';
      int dist, coordset;
      int retval = sscanf (s, "d%dc%d", &dist, &coordset);
      if (retval != 2)
        argp_error (state, "malformed type sequence `%s'", s);
      if (dist != 1 && dist != 2)
        argp_error (state, "malformed type sequence `%s'", s);
      if (dist == 1)
        {
          if (coordset < 1 || coordset > 8)
            argp_error (state, "malformed type sequence `%s'", s);
          app->do_dist = 1;
        }
      else
        {
          if (coordset < 1 || coordset > 6)
            argp_error (state, "malformed type sequence `%s'", s);
          app->do_two_dist = 1;
        }

      app->generate[dist-1][coordset-1] = 1;
      free (s);
    }
  fclose (fp);
  return 1;
}

static void
dump_type (FILE *out, int ar[5][2])
{
  char s[3][3];
  memset (s, 32, sizeof (s));
  char letter = 'A';
  for (int i = 0; i < 5; i++)
    {
      s[ar[i][0]][ar[i][1]] = letter;
      letter++;
    }
  fprintf (out, "  +---+---+---+\n");
  fprintf (out, "  | %c | %c | %c |\n", s[0][0], s[0][1], s[0][2]);
  fprintf (out, "  +---+---+---+\n");
  fprintf (out, "  | %c | %c | %c |\n", s[1][0], s[1][1], s[1][2]);
  fprintf (out, "  +---+---+---+\n");
  fprintf (out, "  | %c | %c | %c |\n", s[2][0], s[2][1], s[2][2]);
  fprintf (out, "  +---+---+---+\n");
}

static int
show_type (FILE *out, char *arg)
{
  if (strcmp (arg, "d1c1") == 0)
    {
      int ar[5][2] = {{1,0}, {1,1}, {1,2}, {2,0}, {2,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c2") == 0)
    {
      int ar[5][2] = {{1,2}, {1,1}, {1,0}, {2,2}, {2,0}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c3") == 0)
    {
      int ar[5][2] = {{1,0}, {0,2}, {2,1}, {1,2}, {2,0}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c4") == 0)
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {2,0}, {1,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c5") == 0)
    {
      int ar[5][2] = {{1,0}, {0,2}, {2,1}, {1,1}, {2,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c6") == 0)
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {2,2}, {1,1}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c7") == 0)
    {
      int ar[5][2] = {{0,2}, {1,1}, {2,0}, {2,2}, {1,0}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d1c8") == 0)
    {
      int ar[5][2] = {{2,0}, {1,1}, {0,2}, {1,0}, {2,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c1") == 0)
    {
      int ar[5][2] = {{0,2}, {1,1}, {2,0}, {1,2}, {2,1}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c2") == 0)
    {
      int ar[5][2] = {{2,0}, {1,1}, {0,2}, {2,1}, {1,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c3") == 0)
    {
      int ar[5][2] = {{0,1}, {2,2}, {1,0}, {2,1}, {1,2}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c4") == 0)
    {
      int ar[5][2] = {{1,0}, {2,2}, {0,1}, {1,2}, {2,1}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c5") == 0)
    {
      int ar[5][2] = {{0,1}, {2,2}, {1,0}, {0,2}, {2,0}};
      dump_type (out, ar);
    }
  else if (strcmp (arg, "d2c6") == 0)
    {
      int ar[5][2] = {{1,0}, {2,2}, {0,1}, {2,0}, {0,2}};
      dump_type (out, ar);
    }
  else
    return 0;
  return 1;
}
static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_3sq_search_coords_t *app = (struct fv_app_3sq_search_coords_t *) state->input;
  char *end = NULL;
  switch (key)
    {
    case 's':
      if (show_type (stdout, arg) == 0)
        argp_error (state, "Invalid value `%s' for --show.", arg);
      exit (0);
      break;
    case 'S':
      app->step = atoi (arg);
      if (app->step <= 0)
        argp_error (state, "Invalid value `%s' for --step.", arg);
      break;
    case 'O':
      app->offset = atoi (arg);
      if (app->offset < 0)
        argp_error (state, "Invalid value `%s' for --offset.", arg);
      break;
    case 'f':
      app->max_floor = strtoull (arg, &end, 10);
      if (end == NULL || *end != '\0')
        argp_error (state, "Invalid value `%s' for --floor.", arg);
      break;
    case 'm':
      app->min = strtold (arg, &end);
      if (end == NULL || *end != '\0')
        argp_error (state, "Invalid value `%s' for --minimum.", arg);
      if (app->min < 0)
        argp_error (state, "Invalid value `%s' for --minimum.", arg);
      app->min /= 100.0;
      break;
    case 'x':
      app->max = strtold (arg, &end);
      if (end == NULL || *end != '\0')
        argp_error (state, "Invalid value `%s' for --maximum.", arg);
      if (app->max < 0)
        argp_error (state, "Invalid value `%s' for --maximum.", arg);
      app->min /= 100.0;
      break;
    case OPT_GENERATE:
      parse_generation_string (state, arg);
      break;
    case 't':
      app->threads = atoi (arg);
      break;
    case ARGP_KEY_ARG:
      if (app->numargs > 1)
        argp_error (state, "too many arguments.");
      app->numargs++;
      if (strcmp (arg, "-") == 0)
        app->infile = stdin;
      else
        app->infile = fopen (arg, "r");
      if (app->infile == NULL)
        argp_error (state, "could not opening `%s' for reading");
      break;
    case ARGP_KEY_INIT:
      app->max = 1;
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    case ARGP_KEY_FINI:
        {
          if (app->min > app->max)
            argp_error (state, "--maximum is less than --minimum");
          int generate[2][8];
          memset (generate, 0, sizeof (generate));
          if (memcmp (generate, app->generate, sizeof (generate)) == 0)
            {
              for (int i = 0; i < 2; i++)
                for (int j = 0; j < 8; j++)
                  app->generate[i][j] = 1;
              app->generate[0][1] = 0;
              app->generate[1][1] = 0;
              app->generate[1][3] = 0;
              app->generate[1][5] = 0;
              //app->generate[1][7] = 0;
              app->do_dist = 1;
              app->do_two_dist = 1;
            }
        }
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "There are 14 ways to generate 3x3 magic squares with 5 or more perfect squares, by laying out a three square progression and then iterating over two cells.  This program reads in a series of three square progressions, iterates over two cells, then does the 14 transformations and then checks to see if a 6th perfect square was created.\vSuitable TYPE values for --generate are: d1c1 d1c2 d1c3 d1c4 d1c5 d1c6 d1c7 d1c8 d2c1 d2c2 d2c3 d2c4 d2c5 d2c6.  `d1c1' means distance 1, coordinate set 1.  d2 means two distances (e.g. difference between squares).  When FILE is not specified or it is `-', the three square progressions are read from the standard input.  A suitable value for --max is 0.000000191.  This program uses 64 bit integers.", 0
};

int
main (int argc, char **argv)
{
  struct fv_app_3sq_search_coords_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_rec;
  app.read_tuple = read_numbers;
  app.out = stdout;
  app.infile = stdin;
  app.threads = 1;
  app.step = 1;
  app.offset = 0;
  argp_parse (&argp, argc, argv, 0, 0, &app);

  return fituvalu_3sq_search_coords (&app);
}
