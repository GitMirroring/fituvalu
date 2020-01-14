/* Copyright (C) 2019, 2020 Ben Asselstine
   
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
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int threesq;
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
generate_614_type_1 (struct fv_app_search_614_t *app, mpz_t n, mpz_t lo, mpz_t hi, mpz_t i, mpz_t j, mpz_t sum, mpz_t sum_minus_middle, mpz_t distance, mpz_t (*s)[3][3], int digit)
{
  // +---+---+---+
  // |   |   | A |
  // +---+---+---+
  // | D | B |   |
  // +---+---+---+
  // | C |   | E |
  // +---+---+---+

  mpz_set ((*s)[2][0], hi);
  mpz_set ((*s)[0][2], lo);

  mpz_set ((*s)[1][0], i);

  mpz_set ((*s)[2][2], j);
  mpz_add ((*s)[0][1], (*s)[2][2], distance);

  mpz_sub ((*s)[0][0], sum_minus_middle, (*s)[2][2]);
  mpz_sub ((*s)[1][2], sum_minus_middle, (*s)[1][0]);
  mpz_sub ((*s)[2][1], sum_minus_middle, (*s)[0][1]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[1][2]) == 0 ||
          mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[0][0]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }

    }
}

static void
generate_614_type_2 (struct fv_app_search_614_t *app, mpz_t n, mpz_t lo, mpz_t hi, mpz_t i, mpz_t j, mpz_t sum, mpz_t sum_minus_middle, mpz_t distance, mpz_t (*s)[3][3], int digit)
{
  // +---+---+---+
  // |   |   | C |
  // +---+---+---+
  // | D | B |   |
  // +---+---+---+
  // | A |   | E |
  // +---+---+---+

  mpz_set ((*s)[2][0], lo);
  mpz_set ((*s)[0][2], hi);

  mpz_set ((*s)[1][0], j);

  mpz_set ((*s)[2][2], i);
  mpz_sub ((*s)[0][1], (*s)[2][2], distance);

  mpz_sub ((*s)[0][0], sum_minus_middle, (*s)[2][2]);
  mpz_sub ((*s)[1][2], sum_minus_middle, (*s)[1][0]);
  mpz_sub ((*s)[2][1], sum_minus_middle, (*s)[0][1]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[1][2]) == 0 ||
          mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[0][0]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }

    }
}

static void
handle_progression (struct fv_app_search_614_t *app, mpz_t n, mpz_t lo, mpz_t hi, mpz_t distance, mpz_t sum, mpz_t sum_minus_middle, mpz_t (*s)[3][3], int digit)
{
  mpz_t i, iroot, j;
  mpz_inits (i, iroot, j, NULL);

  //if E exceeds two times center value it causes [0][0] to go negative
  //so we pick a start for D with that in mind
  mpz_mul_ui (i, (*s)[1][1], 2);
  //mpz_sub (i, i, distance);  we can uncomment this if we're only doing type 1

  mpz_sqrt (iroot, i);
  mpz_mul (i, iroot, iroot);

  while (1)
    {
      mpz_add (j, distance, i);

      int ld = get_last_digit (j);
      if ((digit == 1 && ld == 1) ||
          (digit == 9 && ld == 9) ||
          (digit == 5 && (ld == 1 || ld == 5 || ld == 9)))
        {
          if (mpz_perfect_square_p (j))
            {
              generate_614_type_1 (app, n, lo, hi, i, j, sum, sum_minus_middle, distance, s, digit);
              generate_614_type_2 (app, n, lo, hi, i, j, sum, sum_minus_middle, distance, s, digit);
            }

        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
      if (mpz_cmp_ui (i, 0) <= 0)
        break;
    }
  mpz_clears (i, iroot, j, NULL);
}

static void
generate_progressions (struct fv_app_search_614_t *app, mpz_t n, mpz_t (*s)[3][3])
{
  int ld = get_last_digit (n);
  if (ld != 1 && ld != 5 && ld != 9)
    return;
  mpz_t i, iroot, diff, limit, mm, nn, mn, twomn, lo, hi, sum, sum_minus_middle;
  mpz_inits (i, iroot, diff, limit, mm, nn, mn, twomn, lo, hi, sum, sum_minus_middle, NULL);

  mpz_mul_ui (sum, n, 3);
  mpz_sub (sum_minus_middle, sum, n);

  mpz_cdiv_q_ui (limit, n, 2);
  mpz_set_ui (i, 1);
  mpz_set_ui (iroot, 1);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, n, i);

      if (mpz_perfect_square_p (diff))
        {
          mpz_sqrt (nn, diff);
          mpz_mul (mn, iroot, nn);
          mpz_mul_ui (twomn, mn, 2);
          mpz_set (lo, n);
          mpz_sub (lo, lo, twomn);
          mpz_set (hi, n);
          mpz_add (hi, hi, twomn);
      
          handle_progression (app, n, lo, hi, twomn, sum, sum_minus_middle, s, ld);
        }
      if (mpz_cmp_ui (i, 1) == 0)
        {
          mpz_set_ui (i, 4);
          mpz_set_ui (iroot, 2);
          continue;
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, NULL);
  return;
}

static void*
process_record (void *arg)
{
  char *line = NULL, *end = NULL;
  size_t len = 0;
  mpz_t n, num;
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_search_614_t *app =
    (struct fv_app_search_614_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  mpz_inits (n, num, NULL);
  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read = mpz_inp_raw (n, app->infile);
          if (!read)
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
          mpz_set_str (num, line, 10);
        }
      mpz_set (n, num);
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      //now we work on n
      if (mpz_cmp_ui (n, 1) > 0)
        {
          mpz_set (s[1][1], n);
          generate_progressions (app, n, &s);
        }
    }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);
  mpz_clears (n, num, NULL);

  if (line)
    free (line);
  return NULL;
}

static void*
process_threesq_record (void *arg)
{
  char *line = NULL, *end = NULL;
  size_t len = 0;
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_search_614_t *app =
    (struct fv_app_search_614_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  mpz_t a[3];
  for (int i = 0; i < 3; i++)
    mpz_init (a[i]);

  mpz_t b[3];
  for (int i = 0; i < 3; i++)
    mpz_init (b[i]);

  mpz_t distance, sum, sum_minus_middle;
  mpz_inits (distance, sum, sum_minus_middle, NULL);
  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read =
            binary_read_three_numbers_from_stream (app->infile, a, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
            }
        }
      else
        {
          ssize_t read =
            read_three_numbers_from_stream (app->infile, a, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
              break;
            }
        }
      mpz_set (b[0], a[0]);
      mpz_set (b[1], a[1]);
      mpz_set (b[2], a[2]);
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      //now we work on 3sq
        {
          mpz_set (s[1][1], b[1]);
          mpz_sub (distance, b[1], b[0]);
          mpz_mul_ui (sum, b[1], 3);
          mpz_sub (sum_minus_middle, sum, b[1]);
          int ld = get_last_digit (b[1]);
          if (mpz_cmp_ui (distance, 0) > 0)
            handle_progression (app, b[1], b[0], b[2],
                                distance, sum, sum_minus_middle, &s, ld);
        }
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);

  for (int i = 0; i < 3; i++)
    mpz_clear (a[i]);

  for (int i = 0; i < 3; i++)
    mpz_clear (b[i]);

  mpz_clears (distance, sum, sum_minus_middle, NULL);

  if (line)
    free (line);
  return NULL;
}

int
fituvalu_search_614 (struct fv_app_search_614_t *app)
{
  if (app->threesq)
    run_threads (app, app->threads, process_threesq_record);
  else
    run_threads (app, app->threads, process_record);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_search_614_t *app = (struct fv_app_search_614_t *) state->input;
  switch (key)
    {
    case '3':
      app->threesq = 1;
      break;
    case 'i':
      app->in_binary = 1;
      break;
    case 'o':
      app->display_square = display_binary_square_record;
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
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "threads", 't', "NUM", 0, "Spread the work across NUM threads"},
  { "3sq", '3', 0, OPTION_HIDDEN, "Read in a three square progression instead"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find 3x3 magic squares of the type 6:14 given a FILE containing center values.\vWhen FILE is not provided, it is read from the standard input.  Magic squares of type 6:14 have the following layout of squares vs non-squares:\n"
"  +---+---+---+   +---+---+---+\n"
"  | X |   | X |   | D |   | A |   A,B,C is a three square progression where\n"
"  +---+---+---+   +---+---+---+   B comes from FILE.  Start iterating D\n"
"  |   | X | X |   |   | B | E |   downwards, checking for a new square E at a\n"
"  +---+---+---+   +---+---+---+   distance of B-A below D.\n"
"  | X |   | X |   | C |   | Z |   Z is a square that shakes out.\n"
"  +---+---+---+   +---+---+---+\n"
"                  +---+---+---+\n"
"                  | D |   | C |\n"
"                  +---+---+---+\n"
"                  |   | B | E |\n"
"                  +---+---+---+\n"
"                  | A |   | Z |\n"
"                  +---+---+---+\n",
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
  app.display_square = display_square_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_search_614 (&app);
}
