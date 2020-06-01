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

struct fv_app_search_611_t
{
  int in_binary;
  int num_args;
  int threads;
  FILE *infile;
  FILE *out;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int threesq;
  int subtype;
  int quick;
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
generate_611_type_1 (struct fv_app_search_611_t *app, mpz_t lo, mpz_t hi, mpz_t i, mpz_t j, mpz_t sum, mpz_t sum_minus_middle, mpz_t distance, mpz_t (*s)[3][3])
{

  // +---+---+---+
  // |   |   | A |
  // +---+---+---+
  // |   | B | D |
  // +---+---+---+
  // | C | E |   |
  // +---+---+---+

  mpz_set ((*s)[2][0], hi);
  mpz_set ((*s)[0][2], lo);

  mpz_set ((*s)[1][2], i);

  mpz_set ((*s)[2][1], j);

  mpz_add ((*s)[0][0], (*s)[2][1], distance);

  mpz_sub ((*s)[0][1], sum, (*s)[0][0]);
  mpz_sub ((*s)[0][1], (*s)[0][1], (*s)[0][2]);

  mpz_sub ((*s)[1][0], sum_minus_middle, (*s)[1][2]);
  mpz_sub ((*s)[2][2], sum_minus_middle, (*s)[0][0]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[0][0]) == 0 ||
          mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[1][0]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }
    }
}

static void
generate_611_type_2 (struct fv_app_search_611_t *app, mpz_t lo, mpz_t hi, mpz_t i, mpz_t j, mpz_t sum, mpz_t sum_minus_middle, mpz_t distance, mpz_t (*s)[3][3])
{

  // +---+---+---+
  // |   |   | C |
  // +---+---+---+
  // |   | B | E |
  // +---+---+---+
  // | A | D |   |
  // +---+---+---+

  mpz_set ((*s)[2][0], lo);
  mpz_set ((*s)[0][2], hi);

  mpz_set ((*s)[1][2], j);

  mpz_set ((*s)[2][1], i);

  mpz_sub ((*s)[0][0], (*s)[2][1], distance);

  mpz_sub ((*s)[0][1], sum, (*s)[0][0]);
  mpz_sub ((*s)[0][1], (*s)[0][1], (*s)[0][2]);

  mpz_sub ((*s)[1][0], sum_minus_middle, (*s)[1][2]);
  mpz_sub ((*s)[2][2], sum_minus_middle, (*s)[0][0]);

    {
      int dup = 0;
      if (mpz_cmp ((*s)[1][1], (*s)[0][0]) == 0 ||
          mpz_cmp ((*s)[0][2], (*s)[1][2]) == 0)
        dup = 1;
      //check for dups
      if (!dup &&
          mpz_perfect_square_p ((*s)[1][0]))
        {
          pthread_mutex_lock (&display_lock);
          app->display_square (*s, app->out);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }
    }
}

static void
generate_611_type_1_and_2 (struct fv_app_search_611_t *app, mpz_t lo, mpz_t hi, mpz_t distance, mpz_t sum, mpz_t sum_minus_middle, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, distance2, limit, twoiroot;
  mpz_inits (i, iroot, j, distance2, limit, twoiroot, NULL);

  mpz_mul_ui (distance2, distance, 2);

  mpz_mul_ui (limit, (*s)[1][1], 4);
  mpz_sqrt (iroot, distance2);
  mpz_incr (iroot);
  mpz_mul (i, iroot, iroot);

  while (1)
    {
      mpz_sub (j, i, distance2);
      if (mpz_perfect_square_p (j))
        {
          if (app->subtype <= 1)
            generate_611_type_1 (app, lo, hi, i, j, sum, sum_minus_middle, distance, s);
          if (app->subtype == 2 || app->subtype == 0)
            generate_611_type_2 (app, lo, hi, i, j, sum, sum_minus_middle, distance, s);
        }

      mpz_mul_ui (twoiroot, iroot, 2);
      mpz_add (i, i, twoiroot);
      mpz_incr (i);
      mpz_incr (iroot);

      if (mpz_cmp (i, limit) > 0)
        break;
    }
  mpz_clears (i, iroot, j, distance2, twoiroot, limit, NULL);
}

static void
handle_progression (struct fv_app_search_611_t *app, mpz_t lo, mpz_t hi, mpz_t distance, mpz_t sum, mpz_t sum_minus_middle, mpz_t (*s)[3][3])
{
  generate_611_type_1_and_2 (app, lo, hi, distance, sum, sum_minus_middle, s);
}

static void
generate_progressions (struct fv_app_search_611_t *app, mpz_t n, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot;
  mpz_inits (i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot, NULL);

  mpz_mul_ui (sum, n, 3);
  mpz_mul_ui (sum_minus_middle, n, 2);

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
      
          if (mpz_cmp_ui (twomn, 0) > 0)
            handle_progression (app, lo, hi, twomn, sum, sum_minus_middle, s);
        }
      mpz_mul_ui (twoiroot, iroot, 2);
      mpz_add (i, i, twoiroot);
      mpz_incr (i);
      mpz_incr (iroot);
    }
  mpz_clears (i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot, NULL);
  return;
}

static void
quick_generate_progressions (struct fv_app_search_611_t *app, mpz_t n, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot;
  mpz_inits (i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot, NULL);

  mpz_mul_ui (sum, n, 3);
  mpz_mul_ui (sum_minus_middle, n, 2);

  mpz_cdiv_q_ui (limit, n, 4);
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
      
          if (mpz_cmp_ui (twomn, 0) > 0)
            handle_progression (app, lo, hi, twomn, sum, sum_minus_middle, s);
        }
      mpz_mul_ui (twoiroot, iroot, 2);
      mpz_add (i, i, twoiroot);
      mpz_incr (i);
      mpz_incr (iroot);
    }
  mpz_clears (i, iroot, diff, limit, nn, mn, twomn, lo, hi, sum, sum_minus_middle, twoiroot, NULL);
  return;
}

static void*
process_record (void *arg)
{
  char *line = NULL, *end = NULL;
  size_t len = 0;
  mpz_t n, num;
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_search_611_t *app =
    (struct fv_app_search_611_t *) param->data;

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
          if (app->quick)
            quick_generate_progressions (app, n, &s);
          else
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
  struct fv_app_search_611_t *app =
    (struct fv_app_search_611_t *) param->data;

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
          mpz_mul_ui (sum_minus_middle, b[1], 2);
          if (mpz_cmp_ui (distance, 0) > 0)
            handle_progression (app, b[0], b[2],
                                distance, sum, sum_minus_middle, &s);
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
fituvalu_search_611 (struct fv_app_search_611_t *app)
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
  struct fv_app_search_611_t *app = (struct fv_app_search_611_t *) state->input;
  switch (key)
    {
    case 'q':
      app->quick = 1;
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
  { "quick", 'q', 0, OPTION_HIDDEN, "Do an abridged search"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find 3x3 magic squares of the type 6:11 given a FILE containing center values.\vWhen FILE is not provided, it is read from the standard input.  Magic squares of type 6:11 have the following layout of squares vs non-squares:\n"
"  +---+---+---+   +---+---+---+\n"
"  |   |   | X |   |   |   | A |   A,B,C is a three square progression where\n"
"  +---+---+---+   +---+---+---+   B comes from FILE.  Start iterating F\n"
"  | X | X | X |   | Z | B | F |   upwards, checking for a new square D at a\n"
"  +---+---+---+   +---+---+---+   distance of 2*(B-A) below F.\n"
"  | X | X |   |   | C | D |   |   Z is a suare that shakes out.\n"
"  +---+---+---+   +---+---+---+\n"
"                  +---+---+---+\n"
"                  |   |   | C |\n"
"                  +---+---+---+   (starts iterating F upwards)\n"
"                  | Z | B | D |\n"
"                  +---+---+---+\n"
"                  | A | F |   |\n"
"                  +---+---+---+\n",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_search_611_t app;
  memset (&app, 0, sizeof (app));
  app.threads = 1;
  app.infile = stdin;
  app.out = stdout;
  app.display_square = display_square_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_search_611 (&app);
}
/*

the point of this is to identify information that can help us get more 6:11s.  we want to be able to predict 'center' values (the B values) for 6:11 magic squares.

  +---+---+---+   +---+---+---+
  |   |   | X |   |   |   | A |
  +---+---+---+   +---+---+---+
  | X | X | X |   | Z | B | F |
  +---+---+---+   +---+---+---+
  | X | X |   |   | C | D |   |
  +---+---+---+   +---+---+---+
                  +---+---+---+
                  |   |   | C |
                  +---+---+---+
                  | Z | B | D |
                  +---+---+---+
                  | A | F |   |
                  +---+---+---+

we identified which B values lead to magic squares with 6 perfect squares in the 6:11 configuration, and then here we check for patterns that best fit that data.

understanding the results:
columns are, n1, n2, n3, hits / count = percentage

n1, n2, n3 are a repeating pattern of advancing n1 squares, n2 squares, n3 squares, n1 squares, and represents the value of B in the 6:11 configuration.

hits is how many sixes we hit with this pattern.
count is how many tries there were, starting counting at 1, and ending at the final magic square in our dataset.

our first run has depth of 3, and breadth is 121 in sq-seq-finder.
our input data is limited to the first 853 B values.

121 means that 120 is the maximum and 0 is the minimum.  when a pattern contains a value of 0, it means don't advance at all.

64, 120, 76, 139 / 36419 = 0.003817
84, 76, 44, 178 / 46418 = 0.003835
64, 100, 96, 142 / 36417 = 0.003899
64, 80, 116, 145 / 36420 = 0.003981
64, 104, 92, 157 / 36419 = 0.004311
12, 52, 92, 272 / 60693 = 0.004482
0, 84, 120, 147 / 30948 = 0.004750
84, 0, 120, 147 / 30948 = 0.004750
84, 120, 0, 147 / 30948 = 0.004750
16, 68, 120, 261 / 46416 = 0.005623

well the percentge at a half a percent.  a frequent sum of 204 appears.
we can see the ever-present 16, 68, 120 tuple as the winner here.
a few zeroes and 120s are also here.

second run is depth of 2, and breadth of 2000.

1444, 936, 28 / 2662 = 0.010518
84, 1956, 33 / 3096 = 0.010659
1444, 1276, 25 / 2339 = 0.010688
480, 1444, 36 / 3288 = 0.010949
1920, 1244, 22 / 2006 = 0.010967
1444, 596, 35 / 3114 = 0.011240
924, 1296, 33 / 2854 = 0.011563
1024, 1436, 30 / 2581 = 0.011623
1104, 1548, 29 / 2396 = 0.012104
628, 1888, 38 / 2519 = 0.015085

hmm the pecentage is about 3 times higher.  down from 261 hits to 38 though.
there's no frequent sum,  and the best pair is "628, 1888".

and just for kicks, let's try a depth of 1 and a breadth of 100000.

70328, 2 / 47 = 0.042553
75012, 2 / 45 = 0.044444
77022, 2 / 43 = 0.046512
78772, 2 / 43 = 0.046512
81954, 2 / 41 = 0.048780
88980, 2 / 38 = 0.052632
92292, 2 / 37 = 0.054054

i'm sure we're just in la-la guessing land here.
but maybe 92292 is worth trying.

let's say the minimum count has to be 10 or higher.

648, 10 / 4872 = 0.002053
132, 51 / 23909 = 0.002133
528, 13 / 5981 = 0.002174
372, 19 / 8487 = 0.002239
324, 22 / 9742 = 0.002258
396, 18 / 7973 = 0.002258
672, 11 / 4699 = 0.002341
756, 10 / 4181 = 0.002392
564, 14 / 5600 = 0.002500
876, 10 / 3608 = 0.002772

876 is the best i guess.  132 is a standout though.

so that covers our best guess on how to look forward for more sixes.
this next run is the same as the first but sorted by hits.

4, 8, 0, 853 / 525949 = 0.001622
4, 7, 1, 853 / 788923 = 0.001081
4, 6, 2, 853 / 788923 = 0.001081
4, 5, 3, 853 / 788923 = 0.001081
4, 4, 4, 853 / 788923 = 0.001081
4, 4, 0, 853 / 788923 = 0.001081
4, 3, 5, 853 / 788923 = 0.001081
4, 3, 1, 853 / 1183384 = 0.000721
4, 2, 6, 853 / 788923 = 0.001081
4, 2, 2, 853 / 1183384 = 0.000721
4, 2, 0, 853 / 1051897 = 0.000811
4, 1, 7, 853 / 788923 = 0.001081
4, 1, 3, 853 / 1183384 = 0.000721
4, 1, 1, 853 / 1577845 = 0.000541
4, 0, 8, 853 / 525949 = 0.001622
4, 0, 4, 853 / 788923 = 0.001081
4, 0, 2, 853 / 1051897 = 0.000811
4, 0, 0, 853 / 788923 = 0.001081
3, 1, 8, 853 / 788924 = 0.001081
3, 1, 4, 853 / 1183385 = 0.000721
3, 1, 2, 853 / 1577846 = 0.000541
3, 1, 0, 853 / 1577846 = 0.000541
3, 0, 1, 853 / 1577846 = 0.000541
2, 2, 8, 853 / 788924 = 0.001081
2, 2, 4, 853 / 1183385 = 0.000721
2, 2, 2, 853 / 1577846 = 0.000541
2, 2, 0, 853 / 1577846 = 0.000541
2, 1, 1, 853 / 2366769 = 0.000360
2, 0, 2, 853 / 1577846 = 0.000541
2, 0, 0, 853 / 1577846 = 0.000541
1, 3, 8, 853 / 788924 = 0.001081
1, 3, 4, 853 / 1183385 = 0.000721
1, 3, 2, 853 / 1577846 = 0.000541
1, 3, 0, 853 / 1577846 = 0.000541
1, 2, 1, 853 / 2366769 = 0.000360
1, 2, 0, 853 / 2103795 = 0.000405
1, 1, 2, 853 / 2366769 = 0.000360
1, 1, 1, 853 / 3155692 = 0.000270
1, 1, 0, 853 / 3155692 = 0.000270
1, 0, 3, 853 / 1577846 = 0.000541
1, 0, 2, 853 / 2103795 = 0.000405
1, 0, 1, 853 / 3155692 = 0.000270
1, 0, 0, 853 / 3155692 = 0.000270
0, 4, 8, 853 / 525949 = 0.001622
0, 4, 4, 853 / 788923 = 0.001081
0, 4, 2, 853 / 1051897 = 0.000811
0, 4, 0, 853 / 788923 = 0.001081
0, 3, 1, 853 / 1577846 = 0.000541
0, 2, 2, 853 / 1577846 = 0.000541
0, 2, 0, 853 / 1577846 = 0.000541
0, 1, 3, 853 / 1577846 = 0.000541
0, 1, 2, 853 / 2103795 = 0.000405
0, 1, 1, 853 / 3155692 = 0.000270
0, 1, 0, 853 / 3155692 = 0.000270
0, 0, 4, 853 / 788923 = 0.001081
0, 0, 2, 853 / 1577846 = 0.000541
0, 0, 1, 853 / 3155692 = 0.000270
8, 4, 4, 651 / 591692 = 0.001100

the best is up by 4s and 8s.  interesting.  we can get all of our magic squares by starting at 1 and going up by 4 squares and then 8 squares.

results:

so looking forward for more sixes, pick one of "81954", "88980", or "92292".  Try "876", and "628, 1888", and "16, 68, 120".

we can recalculate quicker by using the pattern "4,8" and still get them all.

but wait, there's more:
what if we do all this again but start at the first B value instead of 1.

our first run has depth of 3, and breadth is 121, and a start of 7225 in sq-seq-finder.

28, 108, 68, 256 / 46421 = 0.005515
112, 24, 68, 256 / 46413 = 0.005516
36, 100, 68, 257 / 46420 = 0.005536
60, 76, 68, 257 / 46420 = 0.005536
16, 120, 68, 258 / 46421 = 0.005558
100, 120, 120, 156 / 27859 = 0.005600
100, 36, 68, 261 / 46415 = 0.005623
120, 16, 68, 261 / 46415 = 0.005623
72, 64, 68, 263 / 46419 = 0.005666
76, 60, 68, 267 / 46420 = 0.005752

it's strange to see so many 68s in the third column which means there will be a frequent sum.  it is 204 (76+60+68)
we can see the ever-present 16,120,68, but the best is "76, 60, 68".  it's a tight distribution though.

no arithmetic progressions here.

we did a little better with a different starting point in terms of percentage.

okay, let's go with depth=2 breadth = 2000 and see how that shakes out.

340, 1360, 65 / 3733 = 0.017412
1020, 1360, 48 / 2676 = 0.017937
544, 1972, 46 / 2522 = 0.018239
0, 1020, 59 / 3115 = 0.018941
1020, 0, 59 / 3115 = 0.018941
1020, 1020, 59 / 3115 = 0.018941
340, 1700, 60 / 3114 = 0.019268
340, 680, 121 / 6217 = 0.019463
1360, 1020, 56 / 2673 = 0.020950
1360, 680, 66 / 3124 = 0.021127

hmm, well we did a fair bit better. 
there's something going on with sums 2040 and 1020.
i guess "1360, 680" is the best of the bunch.

okay let's do depth=1, and breadth is 100000

91290, 3 / 38 = 0.078947
96968, 3 / 36 = 0.083333
98260, 3 / 36 = 0.083333
99688, 3 / 35 = 0.085714
93840, 4 / 38 = 0.105263

well 10 percent is high.  does it pan out?  probably not.
and 10 is far better than 5 percent from earlier. wow, big change.

let's do depth=1, breadth is 100000, min hits of 10

3060, 17 / 1044 = 0.016284
1020, 59 / 3115 = 0.018941
5780, 11 / 555 = 0.019820
2040, 32 / 1566 = 0.020434
2380, 28 / 1343 = 0.020849
4080, 19 / 789 = 0.024081
8024, 11 / 404 = 0.027228
7140, 13 / 452 = 0.028761
4760, 20 / 678 = 0.029499
9520, 13 / 343 = 0.037901

well 9520 wins.  we see 1020, 2040 as standouts which are frequent sums from earlier.

so overall, looking forward for more sixes, pick one of "81954", "88980", or "92292", and then one of "98260", "99688", or "93840".  Try "628, 1888", "16, 68, 120", "1360, 680", and "76, 60, 68".  and throw in "876" and "9520".

okay, let's do the first run again but sort on hits to see how it shakes out.

4, 8, 0, 853 / 525936 = 0.001622
4, 7, 1, 853 / 788903 = 0.001081
4, 6, 2, 853 / 788903 = 0.001081
4, 5, 3, 853 / 788903 = 0.001081
4, 4, 4, 853 / 788903 = 0.001081
4, 4, 0, 853 / 788903 = 0.001081
4, 3, 5, 853 / 788903 = 0.001081
4, 3, 1, 853 / 1183354 = 0.000721
4, 2, 6, 853 / 788903 = 0.001081
4, 2, 2, 853 / 1183354 = 0.000721
4, 2, 0, 853 / 1051870 = 0.000811
4, 1, 7, 853 / 788903 = 0.001081
4, 1, 3, 853 / 1183354 = 0.000721
4, 1, 1, 853 / 1577804 = 0.000541
4, 0, 8, 853 / 525936 = 0.001622
4, 0, 4, 853 / 788903 = 0.001081
4, 0, 2, 853 / 1051870 = 0.000811
4, 0, 0, 853 / 788903 = 0.001081
3, 1, 8, 853 / 788904 = 0.001081
3, 1, 4, 853 / 1183354 = 0.000721
3, 1, 2, 853 / 1577805 = 0.000541
3, 1, 0, 853 / 1577805 = 0.000541
3, 0, 1, 853 / 1577805 = 0.000541
2, 2, 8, 853 / 788904 = 0.001081
2, 2, 4, 853 / 1183354 = 0.000721
2, 2, 2, 853 / 1577805 = 0.000541
2, 2, 0, 853 / 1577805 = 0.000541
2, 1, 1, 853 / 2366707 = 0.000360
2, 0, 2, 853 / 1577805 = 0.000541
2, 0, 0, 853 / 1577805 = 0.000541
1, 3, 8, 853 / 788904 = 0.001081
1, 3, 4, 853 / 1183354 = 0.000721
1, 3, 2, 853 / 1577805 = 0.000541
1, 3, 0, 853 / 1577805 = 0.000541
1, 2, 1, 853 / 2366707 = 0.000360
1, 2, 0, 853 / 2103740 = 0.000405
1, 1, 2, 853 / 2366707 = 0.000360
1, 1, 1, 853 / 3155609 = 0.000270
1, 1, 0, 853 / 3155609 = 0.000270
1, 0, 3, 853 / 1577805 = 0.000541
1, 0, 2, 853 / 2103740 = 0.000405
1, 0, 1, 853 / 3155609 = 0.000270
1, 0, 0, 853 / 3155609 = 0.000270
0, 4, 8, 853 / 525936 = 0.001622
0, 4, 4, 853 / 788903 = 0.001081
0, 4, 2, 853 / 1051870 = 0.000811
0, 4, 0, 853 / 788903 = 0.001081
0, 3, 1, 853 / 1577805 = 0.000541
0, 2, 2, 853 / 1577805 = 0.000541
0, 2, 0, 853 / 1577805 = 0.000541
0, 1, 3, 853 / 1577805 = 0.000541
0, 1, 2, 853 / 2103740 = 0.000405
0, 1, 1, 853 / 3155609 = 0.000270
0, 1, 0, 853 / 3155609 = 0.000270
0, 0, 4, 853 / 788903 = 0.001081
0, 0, 2, 853 / 1577805 = 0.000541
0, 0, 1, 853 / 3155609 = 0.000270
4, 4, 2, 656 / 946683 = 0.000693

no better than before. gotta go up by 4,8 to get them all.

this concludes our analysis of anticipating B values in 6:11 magic squares.

in order to get high value 6:11s we can amalgamate these prospective patterns together.
put the lower values in one run, and the higher values in another.

or if i really want to find out which pattern is particularly awesome, run them all separately (and then rehit some similar B values)

or do the work to track which B values we've used and then don't recalculate what we already have but that's a pain but saves a lot of time.

it might be interesting to try the values that are common to all of these patterns (if any.)

also we could consider running this test again but including all D values as B values.

we were hoping to find some grand pattern, and it didn't happen here.

try some of the patterns like so:

sq-seq --pattern="81954" 1 10000000000000000000000000000 | ./search-611
sq-seq --pattern="88980" 1 10000000000000000000000000000 | ./search-611
sq-seq --pattern="92292" 1 10000000000000000000000000000 | ./search-611
sq-seq --pattern="628,1888" 1 10000000000000000000000000000 | ./search-611
sq-seq --pattern="16,68,120" 1 10000000000000000000000000000 | ./search-611
sq-seq --pattern="876" 1 10000000000000000000000000000 | ./search-611

sq-seq --pattern="98260" 7225 10000000000000000000000000000 | ./search-611
sq-seq --pattern="99688" 7225 10000000000000000000000000000 | ./search-611
sq-seq --pattern="93840" 7225 10000000000000000000000000000 | ./search-611
sq-seq --pattern="1360,680" 7225 10000000000000000000000000000 | ./search-611
sq-seq --pattern="76,60,68" 7225 10000000000000000000000000000 | ./search-611
sq-seq --pattern="9520" 7225 10000000000000000000000000000 | ./search-611
*/
