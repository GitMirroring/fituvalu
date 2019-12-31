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

#include <stdio.h>
#include <argp.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <pthread.h>
#include <error.h>
#include "magicsquareutil.h"

pthread_mutex_t read_lock = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t display_lock = PTHREAD_MUTEX_INITIALIZER;

struct fv_app_search_614_t
{
  int in_binary;
  int num_args;
  int threads;
  FILE *infile;
  FILE *out;
};

struct thread_data_t
{
  void *data;
};

static void
run_threads (void *data, int num_threads, void* (*func)(void*))
{
  int retval;
  pthread_t threads[num_threads];
  struct thread_data_t param[num_threads];
  for (int i = 0; i < num_threads; i++)
    {
      param[i].data = data;
      //run process_perfect_square
      if ((retval = pthread_create (&threads[i], NULL, func, &param[i])))
        {
          fprintf (stderr, "can't create a thread!\n");
          return;
        }
    }
  for (int i = 0; i < num_threads; i++)
    pthread_join (threads[i], NULL);
}

static void
generate_614_type_1 (struct fv_app_search_614_t *app, unsigned long long n, unsigned long long lo, unsigned long long hi, long long (*s)[3][3], int digit)
{
  unsigned long long i, iroot, j, sum, distance;

  distance = n - lo;
  sum = n * 3;

  //if E exceeds two times center value it causes [0][0] to go negative
  //so we pick a start for D with that in mind
  i = (*s)[1][1] * 2;
  i = i - distance;

  iroot = sqrtl (i);
  i = iroot * iroot;

// +---+---+---+
// |   |   | A |
// +---+---+---+
// | D | B |   |
// +---+---+---+
// | C |   | E |
// +---+---+---+

  (*s)[2][0] = hi;
  (*s)[0][2] = lo;

  while (1)
    {
      (*s)[1][0] = i;

      j = distance + i;

      (*s)[2][2] = j;
      int ld = (*s)[2][2] % 10;
      if ((digit == 1 && ld == 1) ||
          (digit == 9 && ld == 9) ||
          (digit == 5 && (ld == 1 || ld == 5 || ld == 9)))
        {
          (*s)[0][1] = (*s)[2][2] + distance;

          (*s)[0][0] = sum - (*s)[1][1];
          (*s)[0][0] = (*s)[0][0] - (*s)[2][2];

          (*s)[1][2] = sum - (*s)[1][1];
          (*s)[1][2] = (*s)[1][2] - (*s)[1][0];

          (*s)[2][1] = sum - (*s)[1][1];
          (*s)[2][1] = (*s)[2][1] - (*s)[0][1];

            {
              int dup = 0;
              if ((*s)[1][1] == (*s)[1][2] ||
                  (*s)[1][1] == (*s)[2][2])
                dup = 1;
              //check for dups
              if (!dup &&
                  small_is_square (j) &&
                  small_is_square ((*s)[0][0]))
                {
                  pthread_mutex_lock (&display_lock);
                  fprintf (app->out,
                           "%lld, %lld, %lld, "
                           "%lld, %lld, %lld, "
                           "%lld, %lld, %lld,\n",
                           (*s)[0][0], (*s)[0][1], (*s)[0][2],
                           (*s)[1][0], (*s)[1][1], (*s)[1][2],
                           (*s)[2][0], (*s)[2][1], (*s)[2][2]);
                  fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }

            }
        }
      iroot = iroot - 1;
      i = i - iroot;
      i = i - iroot;
      i = i - 1;
      if (i == 0)
        break;
    }
}

static void
generate_614_type_2 (struct fv_app_search_614_t *app, unsigned long long n, unsigned long long lo, unsigned long long hi, long long (*s)[3][3], int digit)
{
  unsigned long long i, iroot, j, sum, distance;

  distance = n - lo;
  sum = n * 3;

  //back up one distance because although we're counting down,
  //we're checking forwards for perfect squares
  //(max value anywhere in this square is sum)
  i = sum - distance;

  iroot = sqrtl (i);
  i = iroot * iroot;

// +---+---+---+
// | D |   | A |
// +---+---+---+
// |   | B | E |
// +---+---+---+
// | C |   |   |
// +---+---+---+

  (*s)[2][0] = hi;
  (*s)[0][2] = lo;

  while (1)
    {
      (*s)[0][0] = i;
      int ld = (*s)[0][0] % 10;
      if ((digit == 1 && ld == 1) ||
          (digit == 9 && ld == 9) ||
          (digit == 5 && (ld == 1 || ld == 5 || ld == 9)))
        {

          j = distance + i;

          (*s)[1][2] = j;

          (*s)[2][1] = (*s)[0][0] - distance;

          (*s)[0][1] = sum - (*s)[0][0];
          (*s)[0][1] = (*s)[0][1] - (*s)[0][2];

          (*s)[1][0] = sum - (*s)[1][1];
          (*s)[1][0] = (*s)[1][0] - (*s)[1][2];

          (*s)[2][2] = sum - (*s)[1][1];
          (*s)[2][2] = (*s)[2][2] - (*s)[0][0];

            {
              int dup = 0;
              if ((*s)[1][1] == (*s)[1][2] ||
                  (*s)[1][1] == (*s)[2][2])
                dup = 1;
              //check for dups
              if (!dup &&
                  small_is_square (j) &&
                  small_is_square ((*s)[2][2]))
                {
                  pthread_mutex_lock (&display_lock);
                  fprintf (app->out,
                           "%lld, %lld, %lld, "
                           "%lld, %lld, %lld, "
                           "%lld, %lld, %lld,\n",
                           (*s)[0][0], (*s)[0][1], (*s)[0][2],
                           (*s)[1][0], (*s)[1][1], (*s)[1][2],
                           (*s)[2][0], (*s)[2][1], (*s)[2][2]);
                  fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }

            }
        }
      iroot = iroot - 1;
      i = i - iroot;
      i = i - iroot;
      i = i - 1;
      if (i == 0)
        break;
    }
}

static void
handle_progression (struct fv_app_search_614_t *app, unsigned long long n, unsigned long long lo, unsigned long long hi, long long (*s)[3][3], int digit)
{
  generate_614_type_1 (app, n, lo, hi, s, digit);
  generate_614_type_2 (app, n, lo, hi, s, digit);
}

static void
generate_progressions (struct fv_app_search_614_t *app, unsigned long long n, long long (*s)[3][3])
{
  int ld = n % 10;
  if (ld != 1 && ld != 5 && ld != 9)
    return;
  unsigned long long i, iroot, diff, limit, mm, nn, mn, twomn, lo, hi;

  limit = n / 2;
  i = 1;
  iroot = 1;
  while (1)
    {
      if (i > limit)
        break;

      diff = n - i;

      if (small_is_square (diff))
        {
          mm = iroot;
          nn = sqrtl (diff);
          mn = mm * nn;
          twomn = mn * 2;
          lo = n;
          lo = lo - twomn;
          hi = n;
          hi = hi + twomn;
      
          handle_progression (app, n, lo, hi, s, ld);
        }
      if (i == 1)
        {
          i = 4;
          iroot = 2;
          continue;
        }
      i = i + iroot;
      i = i + iroot;
      i = i + 1;
      iroot = iroot + 1;
    }
  return;
}

static void*
process_record (void *arg)
{
  char *line = NULL, *end = NULL;
  size_t len = 0;
  unsigned long long int n, num;
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_search_614_t *app =
    (struct fv_app_search_614_t *) param->data;

  long long s[3][3];

  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          size_t read = fread (&n, sizeof (unsigned long long), 1, app->infile);
          if (read != 1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
            }
        }
      else
        {
          ssize_t read = fv_getline (&line, &len, app->infile);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
              break;
            }
          num = strtoull (line, &end, 10);
        }
      n = num;
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      //now we work on n
        {
          s[1][1] = n;
          generate_progressions (app, n, &s);
        }
    }

  if (line)
    free (line);
  return NULL;
}

int
fituvalu_search_614 (struct fv_app_search_614_t *app)
{
  run_threads (app, app->threads, process_record);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_search_614_t *app = (struct fv_app_search_614_t *) state->input;
  switch (key)
    {
    case 'i':
      app->in_binary = 1;
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 2)
        argp_error (state, "too many arguments");
      else
        {
          app->infile = fopen (arg, "r");
          if (!app->infile)
            argp_error (state, "could not open `%s' for reading");
          app->num_args++;
        }
      break;
    case 't':
      app->threads = atoi (arg);
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    case ARGP_KEY_FINI:
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "threads", 't', "NUM", 0, "Spread the work across NUM threads"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find 3x3 magic squares of the type 6:14 given a FILE containing center values.\vWhen FILE is not provided, it is read from the standard input.  This program is limited to 64-bit integers.  Magic squares of type 6:14 have the following layout of squares vs non-squares:\n"
"  +---+---+---+   +---+---+---+\n"
"  | X |   | X |   | D |   | A |   A,B,C is a three square progression where\n"
"  +---+---+---+   +---+---+---+   B comes from FILE.  Start iterating D\n"
"  |   | X | X |   |   | B | E |   downwards, checking for a new square E at a\n"
"  +---+---+---+   +---+---+---+   distance of B-A below D.\n"
"  | X |   | X |   | C |   | Z |   Z is a square that shakes out.\n"
"  +---+---+---+   +---+---+---+\n",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_search_614_t app;
  memset (&app, 0, sizeof (app));
  app.threads = 1;
  app.infile = stdin;
  app.out = stdout;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_search_614 (&app);
}
