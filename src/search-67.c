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

struct fv_app_search_67_t
{
  int in_binary;
  int num_args;
  int threads;
  FILE *infile;
  FILE *out;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int threesq;
  int subtype;
  int quick_def;
};

struct thread_data_t
{
  void *data;
};

struct mpz_outer_worker_t
{
  mpz_t i, iroot, diff, limit, nn, mn, distance, lo, hi, sum, sum_minus_middle, twoiroot;
};

struct mpz_inner_worker_t
{
  mpz_t i, iroot, j, twoiroot, limit;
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
generate_67_type_1 (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  // +---+---+---+
  // |   |   | A |
  // +---+---+---+
  // | E | B |   |
  // +---+---+---+
  // | C |   | D |
  // +---+---+---+

  mpz_set ((*s)[2][0], w->hi);
  mpz_set ((*s)[0][2], w->lo);

  mpz_set ((*s)[2][2], q->i);
  mpz_set ((*s)[1][0], q->j);

  mpz_add ((*s)[0][1], (*s)[2][2], w->distance);

  mpz_sub ((*s)[2][1], w->sum, (*s)[2][0]);
  mpz_sub ((*s)[2][1], (*s)[2][1], (*s)[2][2]);

  mpz_sub ((*s)[1][2], w->sum_minus_middle, (*s)[1][0]);
  mpz_sub ((*s)[0][0], w->sum_minus_middle, (*s)[2][2]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[1][2]) == 0 ||
          mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[1][2]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }
    }
}

static void
generate_67_type_2 (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  // +---+---+---+
  // |   |   | C |
  // +---+---+---+
  // | D | B |   |
  // +---+---+---+
  // | A |   | E |
  // +---+---+---+

  mpz_set ((*s)[0][2], w->hi);
  mpz_set ((*s)[2][0], w->lo);

  mpz_set ((*s)[2][2], q->j);
  mpz_set ((*s)[1][0], q->i);

  mpz_sub ((*s)[0][1], (*s)[2][2], w->distance);

  mpz_sub ((*s)[2][1], w->sum, (*s)[2][0]);
  mpz_sub ((*s)[2][1], (*s)[2][1], (*s)[2][2]);

  mpz_sub ((*s)[1][2], w->sum_minus_middle, (*s)[1][0]);
  mpz_sub ((*s)[0][0], w->sum_minus_middle, (*s)[2][2]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[1][2]) == 0 ||
          mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[1][2]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }
    }
}

static void
generate_67_type_1_and_2 (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  mpz_mul_ui (q->limit, (*s)[1][1], 4);

  mpz_sqrt (q->iroot, w->distance);
  mpz_incr (q->iroot);
  mpz_mul (q->i, q->iroot, q->iroot);

  while (1)
    {
      mpz_sub (q->j, q->i, w->distance);
      if (mpz_perfect_square_p (q->j))
        {
          if (app->subtype <= 1)
            generate_67_type_1 (app, w, q, s);
          if (app->subtype == 2 || app->subtype == 0)
            generate_67_type_2 (app, w, q, s);
        }
      mpz_mul_ui (q->twoiroot, q->iroot, 2);
      mpz_add (q->i, q->i, q->twoiroot);
      mpz_incr (q->i);
      mpz_incr (q->iroot);
      if (mpz_cmp (q->i, q->limit) > 0)
        break;
    }
}

static void
quick_generate_67_type_1_and_2 (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  mpz_mul_ui (q->limit, (*s)[1][1], 3);

  mpz_sqrt (q->iroot, w->distance);
  mpz_incr (q->iroot);
  mpz_mul (q->i, q->iroot, q->iroot);

  while (1)
    {
      mpz_sub (q->j, q->i, w->distance);
      if (mpz_perfect_square_p (q->j))
        {
          if (app->subtype <= 1)
            generate_67_type_1 (app, w, q, s);
          if (app->subtype == 2 || app->subtype == 0)
            generate_67_type_2 (app, w, q, s);
        }
      mpz_mul_ui (q->twoiroot, q->iroot, 2);
      mpz_add (q->i, q->i, q->twoiroot);
      mpz_incr (q->i);
      mpz_incr (q->iroot);
      if (mpz_cmp (q->i, q->limit) > 0)
        break;
    }
}

static void
handle_progression (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  if (app->quick_def)
    quick_generate_67_type_1_and_2 (app, w, q, s);
  else
    generate_67_type_1_and_2 (app, w, q, s);
}

static void
generate_progressions (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  mpz_mul_ui (w->sum, (*s)[1][1], 3);
  mpz_mul_ui (w->sum_minus_middle, (*s)[1][1], 2);

  mpz_cdiv_q_ui (w->limit, (*s)[1][1], 2);
  mpz_set_ui (w->i, 1);
  mpz_set_ui (w->iroot, 1);
  while (1)
    {
      if (mpz_cmp (w->i, w->limit) > 0)
        break;

      mpz_sub (w->diff, (*s)[1][1], w->i);

      if (mpz_perfect_square_p (w->diff))
        {
          mpz_sqrt (w->nn, w->diff);
          mpz_mul (w->mn, w->iroot, w->nn);
          mpz_mul_ui (w->distance, w->mn, 2);
          mpz_sub (w->lo, (*s)[1][1], w->distance);
          mpz_add (w->hi, (*s)[1][1], w->distance);
      
          if (mpz_cmp_ui (w->distance, 0) > 0)
            handle_progression (app, w, q, s);
        }

      mpz_mul_ui (w->twoiroot, w->iroot, 2);
      mpz_add (w->i, w->i, w->twoiroot);
      mpz_incr (w->i);
      mpz_incr (w->iroot);
    }
  return;
}

static void
quick_generate_progressions (struct fv_app_search_67_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  mpz_mul_ui (w->sum, (*s)[1][1], 3);
  mpz_mul_ui (w->sum_minus_middle, (*s)[1][1], 2);

  mpz_cdiv_q_ui (w->limit, (*s)[1][1], 10);
  mpz_set_ui (w->i, 1);
  mpz_set_ui (w->iroot, 1);
  while (1)
    {
      if (mpz_cmp (w->i, w->limit) > 0)
        break;

      mpz_sub (w->diff, (*s)[1][1], w->i);

      if (mpz_perfect_square_p (w->diff))
        {
          mpz_sqrt (w->nn, w->diff);
          mpz_mul (w->mn, w->iroot, w->nn);
          mpz_mul_ui (w->distance, w->mn, 2);
          mpz_sub (w->lo, (*s)[1][1], w->distance);
          mpz_add (w->hi, (*s)[1][1], w->distance);
      
          if (mpz_cmp_ui (w->distance, 0) > 0)
            handle_progression (app, w, q, s);
        }

      mpz_mul_ui (w->twoiroot, w->iroot, 2);
      mpz_add (w->i, w->i, w->twoiroot);
      mpz_incr (w->i);
      mpz_incr (w->iroot);
    }
  return;
}

static void*
process_record (void *arg)
{
  char *line = NULL, *end = NULL;
  size_t len = 0;
  mpz_t n, num;
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_search_67_t *app =
    (struct fv_app_search_67_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  struct mpz_outer_worker_t w;
  mpz_inits (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.sum, w.sum_minus_middle, w.twoiroot, NULL);
  struct mpz_inner_worker_t q;
  mpz_inits (q.i, q.iroot, q.j, q.twoiroot, q.limit, NULL);
  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read = mpz_inp_raw (s[1][1], app->infile);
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
          mpz_set_str (s[1][1], line, 10);
        }
      mpz_set (n, num);
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      if (mpz_cmp_ui (s[1][1], 1) > 0)
        generate_progressions (app, &w, &q, &s);
    }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);
  mpz_clears (q.i, q.iroot, q.j, q.twoiroot, q.limit, NULL);
  mpz_clears (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.sum, w.sum_minus_middle, w.twoiroot, NULL);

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
  struct fv_app_search_67_t *app =
    (struct fv_app_search_67_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  struct mpz_outer_worker_t w;
  mpz_inits (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.sum, w.sum_minus_middle, w.twoiroot, NULL);
  struct mpz_inner_worker_t q;
  mpz_inits (q.i, q.iroot, q.j, q.twoiroot, q.limit, NULL);

  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read =
            binary_read_3sq_from_stream (app->infile, &w.lo, &s[1][1], &w.hi, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
            }
        }
      else
        {
          ssize_t read =
            read_3sq_from_stream (app->infile, &w.lo, &s[1][1], &w.hi, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
              break;
            }
        }
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      mpz_sub (w.distance, s[1][1], w.lo);
      mpz_mul_ui (w.sum, s[1][1], 3);
      mpz_mul_ui (w.sum_minus_middle, s[1][1], 2);
      if (mpz_cmp_ui (w.distance, 0) > 0)
        handle_progression (app, &w, &q, &s);
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);

  mpz_clears (q.i, q.iroot, q.j, q.twoiroot, q.limit, NULL);
  mpz_clears (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.sum, w.sum_minus_middle, w.twoiroot, NULL);

  if (line)
    free (line);
  return NULL;
}

int
fituvalu_search_67 (struct fv_app_search_67_t *app)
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
  struct fv_app_search_67_t *app = (struct fv_app_search_67_t *) state->input;
  switch (key)
    {
    case 'q':
      app->quick_def = 1;
      break;
    case 's':
      app->subtype = atoi (arg);
      if (app->subtype <= 0 || app->subtype > 2)
        argp_error (state, "invalid subtype");
      break;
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
  { "subtype", 's', "NUM", 0, "Only produce subtype 1 or 2 instead of both"},
  { "quick-def", 'q', 0, OPTION_HIDDEN, "Do an abridged search"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find 3x3 magic squares of the type 6:7 given a FILE containing center values.\vWhen FILE is not provided, it is read from the standard input.  Magic squares of type 6:7 have the following layout of squares vs non-squares:\n"
"  +---+---+---+   +---+---+---+\n"
"  |   |   | X |   |   |   | A |   A,B,C is a three square progression where\n"
"  +---+---+---+   +---+---+---+   B comes from FILE.  Start iterating E\n"
"  | X | X | X |   | D | B | Z |   upwards, checking for a new square D at a\n"
"  +---+---+---+   +---+---+---+   distance of B-A below E.\n"
"  | X |   | X |   | C |   | E |   Z is a square that shakes out.\n"
"  +---+---+---+   +---+---+---+\n"
"                  +---+---+---+\n"
"                  |   |   | C |\n"
"                  +---+---+---+  (starts iterating F upwards)\n"
"                  | F | B | Z |\n"
"                  +---+---+---+\n"
"                  | A |   | E |\n"
"                  +---+---+---+\n",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_search_67_t app;
  memset (&app, 0, sizeof (app));
  app.threads = 1;
  app.infile = stdin;
  app.out = stdout;
  app.display_square = display_square_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_search_67 (&app);
}
/*

the point of this is to identify information that can help us get more 6:7s.  we want to be able to predict 'center' values (the B values) for 6:7 magic squares.

  +---+---+---+   +---+---+---+
  |   |   | X |   |   |   | A |
  +---+---+---+   +---+---+---+
  | X | X | X |   | E | B | Z |
  +---+---+---+   +---+---+---+
  | X |   | X |   | C |   | D |
  +---+---+---+   +---+---+---+
                  +---+---+---+
                  |   |   | C |
                  +---+---+---+
                  | D | B | Z |
                  +---+---+---+
                  | A |   | E |
                  +---+---+---+

we identified which B values lead to magic squares with 6 perfect squares in the 6:7 configuration, and then here we check for patterns that best fit that data.

understanding the results:
columns are, n1, n2, n3, hits / count = percentage

n1, n2, n3 are a repeating pattern of advancing n1 squares, n2 squares, n3 squares, n1 squares, and represents the value of B in the 6:7 configuration.

hits is how many sixes we hit with this pattern.
count is how many tries there were, starting counting at 1, and ending at the final magic square in our dataset.

our first run has depth of 3, and breadth is 121 in sq-seq-finder.
our input data is limited to the first 802 B values.

121 means that 120 is the maximum and 0 is the minimum.  when a pattern contains a value of 0, it means don't advance at all.

64, 76, 120, 252 / 36429 = 0.006918
28, 116, 88, 288 / 40824 = 0.007055
64, 104, 92, 281 / 36433 = 0.007713
0, 84, 120, 240 / 30959 = 0.007752
84, 0, 120, 240 / 30959 = 0.007752
84, 120, 0, 240 / 30959 = 0.007752
64, 80, 116, 284 / 36433 = 0.007795
64, 100, 96, 284 / 36430 = 0.007796
64, 120, 76, 285 / 36429 = 0.007823
16, 68, 120, 426 / 46428 = 0.009175

well, we see some zeroes and some 120s. we didn't quite make it to 1 percent.
normally i would disregard the 16,68,120 because it has a 120 in it (our max breadth), but the next best that doesn't have a 120 is too low.
popular sums here are 204 and 260.  (e.g. 16+68+120)

and hey look it's another arithmetic progression: "16, 68, 120"
what's up with that?  is this a thing across all or a subset of types?

second run is depth of 2, and breadth of 2000.
1104, 1548, 51 / 2403 = 0.021223
84, 936, 133 / 6199 = 0.021455
1104, 1106, 62 / 2885 = 0.021490
424, 1616, 68 / 3119 = 0.021802
1884, 1596, 42 / 1834 = 0.022901
1104, 936, 72 / 3135 = 0.022967
144, 1596, 85 / 3640 = 0.023352
424, 1276, 88 / 3741 = 0.023523
724, 1016, 87 / 3656 = 0.023796
1884, 1886, 46 / 1699 = 0.027075

hmm the pecentage is about 3 times higher.  down from 426 hits to 46 though.
there's a worry that we're just trying to predict somewhat random numbers here, and that any of the top 5 are just as good.   there's no frequent sum.

and just for kicks, let's try a depth of 1 and a breadth of 100000.

54456, 3 / 61 = 0.049180
83904, 2 / 40 = 0.050000
84256, 2 / 40 = 0.050000
86730, 2 / 39 = 0.051282
99984, 2 / 34 = 0.058824

i'm sure we're just in la-la guessing land here.
but maybe 99984 is worth trying.

let's say the minimum count has to be 10 or higher.
168, 80 / 18795 = 0.004256
1272, 11 / 2486 = 0.004425
504, 28 / 6269 = 0.004466
1068, 14 / 2963 = 0.004725
1008, 15 / 3138 = 0.004780
336, 45 / 9400 = 0.004787
1344, 13 / 2355 = 0.005520
672, 26 / 4704 = 0.005527
2136, 10 / 1485 = 0.006734
2148, 10 / 1476 = 0.006775

2148 is the best i guess.  168 is a bit of a standout.

so that covers our best guess on how to look forward for more sixes.
this next run is the same as the first but sorted by hits.

4, 8, 0, 1224 / 526064 = 0.002327
4, 7, 1, 1224 / 789096 = 0.001551
4, 6, 2, 1224 / 789096 = 0.001551
4, 5, 3, 1224 / 789096 = 0.001551
4, 4, 4, 1224 / 789096 = 0.001551
4, 4, 0, 1224 / 789096 = 0.001551
4, 3, 5, 1224 / 789096 = 0.001551
4, 3, 1, 1224 / 1183644 = 0.001034
4, 2, 6, 1224 / 789096 = 0.001551
4, 2, 2, 1224 / 1183644 = 0.001034
4, 2, 0, 1224 / 1052128 = 0.001163
4, 1, 7, 1224 / 789096 = 0.001551
4, 1, 3, 1224 / 1183644 = 0.001034
4, 1, 1, 1224 / 1578192 = 0.000776
4, 0, 8, 1224 / 526064 = 0.002327
4, 0, 4, 1224 / 789096 = 0.001551
4, 0, 2, 1224 / 1052128 = 0.001163
4, 0, 0, 1224 / 789096 = 0.001551
3, 1, 8, 1224 / 789096 = 0.001551
3, 1, 4, 1224 / 1183644 = 0.001034
3, 1, 2, 1224 / 1578192 = 0.000776
3, 1, 0, 1224 / 1578192 = 0.000776
3, 0, 1, 1224 / 1578192 = 0.000776
2, 2, 8, 1224 / 789096 = 0.001551
2, 2, 4, 1224 / 1183644 = 0.001034
2, 2, 2, 1224 / 1578192 = 0.000776
2, 2, 0, 1224 / 1578192 = 0.000776
2, 1, 1, 1224 / 2367288 = 0.000517
2, 0, 2, 1224 / 1578192 = 0.000776
2, 0, 0, 1224 / 1578192 = 0.000776
1, 3, 8, 1224 / 789096 = 0.001551
1, 3, 4, 1224 / 1183644 = 0.001034
1, 3, 2, 1224 / 1578192 = 0.000776
1, 3, 0, 1224 / 1578192 = 0.000776
1, 2, 1, 1224 / 2367288 = 0.000517
1, 2, 0, 1224 / 2104256 = 0.000582
1, 1, 2, 1224 / 2367288 = 0.000517
1, 1, 1, 1224 / 3156384 = 0.000388
1, 1, 0, 1224 / 3156384 = 0.000388
1, 0, 3, 1224 / 1578192 = 0.000776
1, 0, 2, 1224 / 2104256 = 0.000582
1, 0, 1, 1224 / 3156384 = 0.000388
1, 0, 0, 1224 / 3156384 = 0.000388
0, 4, 8, 1224 / 526064 = 0.002327
0, 4, 4, 1224 / 789096 = 0.001551
0, 4, 2, 1224 / 1052128 = 0.001163
0, 4, 0, 1224 / 789096 = 0.001551
0, 3, 1, 1224 / 1578192 = 0.000776
0, 2, 2, 1224 / 1578192 = 0.000776
0, 2, 0, 1224 / 1578192 = 0.000776
0, 1, 3, 1224 / 1578192 = 0.000776
0, 1, 2, 1224 / 2104256 = 0.000582
0, 1, 1, 1224 / 3156384 = 0.000388
0, 1, 0, 1224 / 3156384 = 0.000388
0, 0, 4, 1224 / 789096 = 0.001551
0, 0, 2, 1224 / 1578192 = 0.000776
0, 0, 1, 1224 / 3156384 = 0.000388
4, 8, 8, 1001 / 473459 = 0.002114

the best is up by 4s and 8s.

results:

so looking forward for more sixes, pick one of "99984", "86730", or "84256".  Try "2148", and "1884, 1886", and "16, 68, 120".

we can recalculate quicker by using the pattern "4,8" and still get them all.

but wait, there's more:
what if we do all this again but start at the first B value instead of 1.

our first run has depth of 3, and breadth is 121, and a start of 625 in sq-seq-finder.

100, 98, 102, 300 / 31580 = 0.009500
100, 99, 101, 300 / 31580 = 0.009500
100, 92, 108, 306 / 31581 = 0.009689
100, 84, 116, 308 / 31581 = 0.009753
100, 96, 104, 310 / 31581 = 0.009816
100, 108, 92, 311 / 31579 = 0.009848
100, 116, 84, 315 / 31578 = 0.009975
100, 104, 96, 316 / 31580 = 0.010006
100, 120, 80, 361 / 31583 = 0.011430
100, 80, 120, 365 / 31585 = 0.011556

well this looks like something, with them all starting with 100, and all of the sums adding up to 300 (e.g. 100+98+102).
no arithmetic progressions here.

the best of the bunch is "100, 80, 120".  i don't mind that it has the max breadth of 120 as i expect they're all about the same.

we did a little better with a different starting point in terms of percentage but it's not the big win we're looking for.

okay, let's go with depth=2 breadth = 2000 and see how that shakes out.

1600, 1000, 58 / 2459 = 0.023587
60, 960, 147 / 6204 = 0.023694
400, 1640, 74 / 3118 = 0.023733
1080, 960, 78 / 3138 = 0.024857
1420, 1640, 53 / 2089 = 0.025371
120, 1620, 94 / 3645 = 0.025789
1860, 1620, 48 / 1838 = 0.026115
700, 1040, 96 / 3662 = 0.026215
1860, 1910, 47 / 1702 = 0.027615
400, 1300, 105 / 3747 = 0.028022

well "400,1300" looks very round, and we did a tiny bit better.  we matched many more hits though.  

okay let's do depth=1, and breadth is 100000

97175, 3 / 36 = 0.083333
73800, 4 / 47 = 0.085106
98640, 3 / 35 = 0.085714
99050, 3 / 35 = 0.085714
77540, 4 / 45 = 0.088889
77740, 4 / 45 = 0.088889

well nearly 9 percent is high.  does it pan out?  probably not.

let's do depth=1, breadth is 100000, min hits of 10
600, 77 / 5285 = 0.014570
1800, 26 / 1767 = 0.014714
4400, 11 / 727 = 0.015131
900, 54 / 3536 = 0.015271
3300, 17 / 970 = 0.017526
3600, 16 / 889 = 0.017998
2100, 29 / 1526 = 0.019004
6300, 10 / 511 = 0.019569
4200, 16 / 767 = 0.020860
6600, 13 / 491 = 0.026477

well the 600 stands out, and is a multiple of 1800, 3600, 6600, etc.
it seems they have a large greatest common divisor.

so overall, looking forward for more sixes, pick one of "99984", "86730", or "84256", and then one of "99050", "77540", or "77740".  Try "1884, 1886", "16, 68, 120", "1400, 300", and "100, 80, 120".  and throw in "2148" and "600".

okay, let's do the first run again but sort on hits to see how it shakes out.

4, 8, 0, 1224 / 526061 = 0.002327
4, 7, 1, 1224 / 789091 = 0.001551
4, 6, 2, 1224 / 789091 = 0.001551
4, 5, 3, 1224 / 789091 = 0.001551
4, 4, 4, 1224 / 789091 = 0.001551
4, 4, 0, 1224 / 789091 = 0.001551
4, 3, 5, 1224 / 789091 = 0.001551
4, 3, 1, 1224 / 1183636 = 0.001034
4, 2, 6, 1224 / 789091 = 0.001551
4, 2, 2, 1224 / 1183636 = 0.001034
4, 2, 0, 1224 / 1052121 = 0.001163
4, 1, 7, 1224 / 789091 = 0.001551
4, 1, 3, 1224 / 1183636 = 0.001034
4, 1, 1, 1224 / 1578181 = 0.000776
4, 0, 8, 1224 / 526061 = 0.002327
4, 0, 4, 1224 / 789091 = 0.001551
4, 0, 2, 1224 / 1052121 = 0.001163
4, 0, 0, 1224 / 789091 = 0.001551
3, 1, 8, 1224 / 789091 = 0.001551
3, 1, 4, 1224 / 1183636 = 0.001034
3, 1, 2, 1224 / 1578181 = 0.000776
3, 1, 0, 1224 / 1578181 = 0.000776
3, 0, 1, 1224 / 1578181 = 0.000776
2, 2, 8, 1224 / 789091 = 0.001551
2, 2, 4, 1224 / 1183636 = 0.001034
2, 2, 2, 1224 / 1578181 = 0.000776
2, 2, 0, 1224 / 1578181 = 0.000776
2, 1, 1, 1224 / 2367271 = 0.000517
2, 0, 2, 1224 / 1578181 = 0.000776
2, 0, 0, 1224 / 1578181 = 0.000776
1, 3, 8, 1224 / 789091 = 0.001551
1, 3, 4, 1224 / 1183636 = 0.001034
1, 3, 2, 1224 / 1578181 = 0.000776
1, 3, 0, 1224 / 1578181 = 0.000776
1, 2, 1, 1224 / 2367271 = 0.000517
1, 2, 0, 1224 / 2104241 = 0.000582
1, 1, 2, 1224 / 2367271 = 0.000517
1, 1, 1, 1224 / 3156361 = 0.000388
1, 1, 0, 1224 / 3156361 = 0.000388
1, 0, 3, 1224 / 1578181 = 0.000776
1, 0, 2, 1224 / 2104241 = 0.000582
1, 0, 1, 1224 / 3156361 = 0.000388
1, 0, 0, 1224 / 3156361 = 0.000388
0, 4, 8, 1224 / 526061 = 0.002327
0, 4, 4, 1224 / 789091 = 0.001551
0, 4, 2, 1224 / 1052121 = 0.001163
0, 4, 0, 1224 / 789091 = 0.001551
0, 3, 1, 1224 / 1578181 = 0.000776
0, 2, 2, 1224 / 1578181 = 0.000776
0, 2, 0, 1224 / 1578181 = 0.000776
0, 1, 3, 1224 / 1578181 = 0.000776
0, 1, 2, 1224 / 2104241 = 0.000582
0, 1, 1, 1224 / 3156361 = 0.000388
0, 1, 0, 1224 / 3156361 = 0.000388
0, 0, 4, 1224 / 789091 = 0.001551
0, 0, 2, 1224 / 1578181 = 0.000776
0, 0, 1, 1224 / 3156361 = 0.000388
8, 8, 4, 1001 / 473456 = 0.002114

no better than before. gotta go up by 4,8 to get them all.

this concludes our analysis of anticipating B values in 6:7 magic squares.

in order to get high value 6:7s we can amalgamate these prospective patterns together.
put the lower values in one run, and the higher values in another.

or if i really want to find out which pattern is particularly awesome, run them all separately (and then rehit some similar B values)

or do the work to track which B values we've used and then don't recalculate what we already have but that's a pain but saves a lot of time.

it might be interesting to try the values that are common to all of these patterns (if any.)

also we could consider running this test again but including all D values as B values.

we were hoping to find some grand pattern, and it didn't happen here.

try some of the patterns like so:

sq-seq --pattern="99984" 1 10000000000000000000000000000 | ./search-67
sq-seq --pattern="86730" 1 10000000000000000000000000000 | ./search-67
sq-seq --pattern="84256" 1 10000000000000000000000000000 | ./search-67
sq-seq --pattern="1884,1886" 1 10000000000000000000000000000 | ./search-67
sq-seq --pattern="16,68,120" 1 10000000000000000000000000000 | ./search-67
sq-seq --pattern="2148" 1 10000000000000000000000000000 | ./search-67

sq-seq --pattern="99050" 625 10000000000000000000000000000 | ./search-67
sq-seq --pattern="77540" 625 10000000000000000000000000000 | ./search-67
sq-seq --pattern="77740" 625 10000000000000000000000000000 | ./search-67
sq-seq --pattern="400,1300" 625 10000000000000000000000000000 | ./search-67
sq-seq --pattern="100,80,120" 625 10000000000000000000000000000 | ./search-67
sq-seq --pattern="600" 625 10000000000000000000000000000 | ./search-67
*/
