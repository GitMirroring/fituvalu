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

struct fv_app_search_66_t
{
  int in_binary;
  int num_args;
  int threads;
  FILE *infile;
  FILE *out;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  double median;
  double max;
  double percent;
  int mult;
  int threesq;
};

struct thread_data_t
{
  void *data;
};

struct mpz_outer_worker_t
{
  mpz_t i, iroot, diff, limit, nn, mn, distance, lo, hi, twoiroot;
};

struct mpz_inner_worker_t
{
  mpz_t sum, i, j, iroot, distance2, twoiroot, limit;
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
generate_66_type_1 (struct fv_app_search_66_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  int odd = 0;
  //  +---+---+---+
  //  |   | A |   |
  //  +---+---+---+
  //  | C |   | E |
  //  +---+---+---+
  //  |   | D | B |
  //  +---+---+---+

  mpz_mul_ui (q->limit, w->hi, app->mult);

  mpz_mul_ui (q->distance2, w->distance, 2);

  mpz_sqrt (q->iroot, q->distance2);
  mpz_incr (q->iroot);
  mpz_mul (q->i, q->iroot, q->iroot);

  //iterate from sum upwards, checking downwards for another square
  //we end at sum because we want at most two negative numbers
  //three negatives means we can't find a seven
  while (1)
    {
      mpz_sub (q->j, q->i, q->distance2);

      mpz_set ((*s)[0][1], w->lo);
      mpz_set ((*s)[1][0], w->hi);

      mpz_set ((*s)[2][1], q->i);
      mpz_set ((*s)[1][2], q->j);

      mpz_add ((*s)[0][0], q->j, w->distance);

      if (mpz_cmp ((*s)[2][1], (*s)[0][1]) > 0)
        {
          mpz_sub (q->sum, (*s)[2][1], (*s)[0][1]);
          odd = mpz_odd_p (q->sum);
          if (!odd)
            {
              mpz_cdiv_q_ui (q->sum, q->sum, 2);
              mpz_add ((*s)[1][1], (*s)[0][1], q->sum);
            }
        }
      else
        {
          mpz_sub (q->sum, (*s)[0][1], (*s)[2][1]);
          odd = mpz_odd_p (q->sum);
          if (!odd)
            {
              mpz_cdiv_q_ui (q->sum, q->sum, 2);
              mpz_add ((*s)[1][1], (*s)[2][1], q->sum);
            }
        }
      if (!odd)
        {
          mpz_mul_ui (q->sum, (*s)[1][1], 3);

          if (mpz_perfect_square_p ((*s)[1][1]) && mpz_perfect_square_p (q->j))
            {
              mpz_sub ((*s)[0][2], q->sum, (*s)[0][1]);
              mpz_sub ((*s)[0][2], (*s)[0][2], (*s)[0][0]);

              mpz_sub ((*s)[2][0], q->sum, (*s)[2][1]);
              mpz_sub ((*s)[2][0], (*s)[2][0], (*s)[2][2]);

              int dup = 0;
              if (mpz_cmp ((*s)[1][1], (*s)[0][0]) == 0 ||
                  mpz_cmp ((*s)[1][1], (*s)[2][2]) == 0 ||
                  mpz_cmp ((*s)[1][1], (*s)[1][0]) == 0)
                dup = 1;

              if (!dup)
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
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
handle_progression (struct fv_app_search_66_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q, mpz_t (*s)[3][3])
{
  generate_66_type_1 (app, w, q, s);
}

static void
generate_progressions (struct fv_app_search_66_t *app, struct mpz_outer_worker_t *w, struct mpz_inner_worker_t *q,  mpz_t (*s)[3][3])
{
  mpz_cdiv_q_ui (w->limit, (*s)[2][2], 2);
  mpz_set_ui (w->i, 1);
  mpz_set_ui (w->iroot, 1);

  while (1)
    {
      if (mpz_cmp (w->i, w->limit) > 0)
        break;

      mpz_sub (w->diff, (*s)[2][2], w->i);

      if (mpz_perfect_square_p (w->diff))
        {
          mpz_sqrt (w->nn, w->diff);
          mpz_mul (w->mn, w->iroot, w->nn);
          mpz_mul_ui (w->distance, w->mn, 2);
          mpz_sub (w->lo, (*s)[2][2], w->distance);
          mpz_add (w->hi, (*s)[2][2], w->distance);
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
  struct fv_app_search_66_t *app =
    (struct fv_app_search_66_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);
  struct mpz_outer_worker_t w;
  mpz_inits (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.twoiroot, NULL);
  struct mpz_inner_worker_t q;
  mpz_inits (q.sum, q.i, q.j, q.iroot, q.distance2, q.twoiroot, q.limit, NULL);
  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read = mpz_inp_raw (s[2][2], app->infile);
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
          mpz_set_str (s[2][2], line, 10);
        }
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      if (mpz_cmp_ui (s[2][2], 1) > 0)
        generate_progressions (app, &w, &q, &s);
    }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);
  
  mpz_clears (q.sum, q.i, q.j, q.iroot, q.distance2, q.twoiroot, q.limit, NULL);
  mpz_clears (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.twoiroot, NULL);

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
  struct fv_app_search_66_t *app =
    (struct fv_app_search_66_t *) param->data;

  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  struct mpz_outer_worker_t w;
  mpz_inits (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.twoiroot, NULL);
  struct mpz_inner_worker_t q;
  mpz_inits (q.sum, q.i, q.j, q.iroot, q.distance2, q.twoiroot, q.limit, NULL);

  while (1)
    {
      //go get the next progression to work on
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);

      if (app->in_binary)
        {
          ssize_t read =
            binary_read_3sq_from_stream (app->infile, &w.lo, &s[2][2], &w.hi, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
            }
        }
      else
        {
          ssize_t read =
            read_3sq_from_stream (app->infile, &w.lo, &s[2][2], &w.hi, &line, &len);
          if (read == -1)
            {
              if (app->threads > 1)
                pthread_mutex_unlock (&read_lock);
              break;
            }
        }
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);

      mpz_sub (w.distance, s[2][2], w.lo);
      if (mpz_cmp_ui (w.distance, 0) > 0)
        handle_progression (app, &w, &q, &s);
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);

  mpz_clears (q.sum, q.i, q.j, q.iroot, q.distance2, q.twoiroot, q.limit, NULL);
  mpz_clears (w.i, w.iroot, w.diff, w.limit, w.nn, w.mn, w.distance, w.lo, w.hi, w.twoiroot, NULL);
  if (line)
    free (line);
  return NULL;
}

int
fituvalu_search_66 (struct fv_app_search_66_t *app)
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
  char *end = NULL;
  struct fv_app_search_66_t *app = (struct fv_app_search_66_t *) state->input;
  switch (key)
    {
    case '3':
      app->threesq = 1;
      break;
    case 'm':
      app->percent = strtod (arg, &end);
      if (end == NULL || *end != '\0' || app->percent <= 0)
        argp_error (state, "invalid argument `%s' to option --multiply", arg);
      break;
      app->percent /= 100.0;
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
      app->mult = ceil (app->max * app->percent);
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
  { "multiply", 'm', "PERC", 0, "Find a starting point for F by multiplying C by a value between 1 and 9755.2353 expressed as a percent (1-100)"},
  { "3sq", '3', 0, OPTION_HIDDEN, "Read in a three square progression instead"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find 3x3 magic squares of the type 6:6 given a FILE containing bottom right values.\vWhen FILE is not provided, it is read from the standard input.  The default value for PERC is 0.040213606482060736.  Magic squares of type 6:6 have the following layout of squares vs non-squares:\n"
"  +---+---+---+   +---+---+---+\n"
"  |   | X |   |   |   | A |   |   A,B,C is a three square progression where\n"
"  +---+---+---+   +---+---+---+   B comes from FILE.  Start iterating F\n"
"  | X | X | X |   | C | Z | D |   upwards checking for a new square D at a\n"
"  +---+---+---+   +---+---+---+   distance of 2*(B-A) below F.\n"
"  |   | X | X |   |   | F | B |   Z is a square that shakes out.\n"
"  +---+---+---+   +---+---+---+\n",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_search_66_t app;
  memset (&app, 0, sizeof (app));
  app.threads = 1;
  app.infile = stdin;
  app.out = stdout;
  app.median = 1.3137;
  app.max = 9800.4142;
  app.percent = (app.median * 3.0) / app.max;
  app.display_square = display_square_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_search_66 (&app);
}
/*

the point of this is to identify information that can help us get more 6:6s.  we want to be able to predict 'center' values (the B values) for 6:6 magic squares.

  +---+---+---+   +---+---+---+
  |   | X |   |   |   | A |   |
  +---+---+---+   +---+---+---+
  | X | X | X |   | C | Z | D |
  +---+---+---+   +---+---+---+
  |   | X | X |   |   | F | B |
  +---+---+---+   +---+---+---+

we identified which B values lead to magic squares with 6 perfect squares in the 6:6 configuration, and then here we check for patterns that best fit that data.

understanding the results:
columns are, n1, n2, n3, hits / count = percentage

n1, n2, n3 are a repeating pattern of advancing n1 squares, n2 squares, n3 squares, n1 squares, and represents the value of B in the 6:6 configuration.

hits is how many sixes we hit with this pattern.
count is how many tries there were, starting counting at 1, and ending at the final magic square in our dataset.

our first run has depth of 3, and breadth is 121 in sq-seq-finder.
our input data is limited to the first 1224 B values.

121 means that 120 is the maximum and 0 is the minimum.  when a pattern contains a value of 0, it means don't advance at all.

88, 56, 108, 68 / 37554 = 0.001811
12, 52, 92, 110 / 60657 = 0.001813
90, 112, 50, 69 / 37553 = 0.001837
6, 84, 78, 104 / 56329 = 0.001846
90, 106, 56, 71 / 37552 = 0.001891
88, 86, 78, 72 / 37558 = 0.001917
88, 92, 72, 72 / 37554 = 0.001917
90, 54, 108, 73 / 37554 = 0.001944
90, 84, 78, 77 / 37557 = 0.002050
90, 90, 72, 77 / 37554 = 0.002050

well these are some small percentages.
there are no zeroes or 120s so that's good.
most of the sums add up to 252, so perhaps that's a better breadth to use than 121. e.g. 90+90+72=252

and hey look it's another arithmetic progression: "12, 52, 92"

second run is depth of 2, and breadth of 2000.
1546, 1786, 9 / 1898 = 0.004742
1800, 1284, 10 / 2049 = 0.004880
1182, 1926, 10 / 2033 = 0.004919
610, 1834, 13 / 2584 = 0.005031
1602, 414, 16 / 3136 = 0.005102
1260, 1068, 14 / 2715 = 0.005157
1182, 1002, 15 / 2893 = 0.005185
1596, 1734, 10 / 1898 = 0.005269
1240, 1820, 11 / 2068 = 0.005319
1780, 1964, 9 / 1691 = 0.005322

hmm the pecentage is about 2 times higher.  down from 77 hits to 9 though.
there's a worry that we're just trying to predict somewhat random numbers here, and that any of the top 5 are just as good.   there's no frequent sum.

and just for kicks, let's try a depth of 1 and a breadth of 100000.
74592, 2 / 45 = 0.044444
76788, 2 / 44 = 0.045455
97614, 2 / 35 = 0.057143
99456, 2 / 34 = 0.058824

i'm sure we're just in la-la guessing land here.
but maybe 99456 is worth trying.

let's say the minimum count has to be 10 or higher.
360, 11 / 8765 = 0.001255
348, 12 / 9065 = 0.001324
204, 21 / 15466 = 0.001358
228, 19 / 13839 = 0.001373
252, 18 / 12519 = 0.001438
420, 11 / 7513 = 0.001464
342, 15 / 9225 = 0.001626
372, 14 / 8485 = 0.001650
504, 11 / 6260 = 0.001757
408, 14 / 7737 = 0.001809

408 is the best i guess.  and there's a 204 farther back.  is there a 306? nope.

so that covers our best guess on how to look forward for more sixes.
this next run is the same as the first but sorted by hits.

4, 2, 0, 802 / 1051323 = 0.000763
4, 1, 1, 802 / 1576984 = 0.000509
4, 0, 2, 802 / 1051323 = 0.000763
3, 1, 2, 802 / 1576985 = 0.000509
2, 2, 2, 802 / 1576985 = 0.000509
2, 2, 0, 802 / 1576985 = 0.000509
2, 1, 1, 802 / 2365477 = 0.000339
2, 0, 2, 802 / 1576985 = 0.000509
2, 0, 0, 802 / 1576985 = 0.000509
1, 3, 2, 802 / 1576985 = 0.000509
1, 2, 0, 802 / 2102647 = 0.000381
1, 1, 2, 802 / 2365478 = 0.000339
1, 1, 1, 802 / 3153970 = 0.000254
1, 1, 0, 802 / 3153970 = 0.000254
1, 0, 2, 802 / 2102647 = 0.000381
1, 0, 1, 802 / 3153970 = 0.000254
1, 0, 0, 802 / 3153970 = 0.000254
0, 4, 2, 802 / 1051323 = 0.000763
0, 2, 2, 802 / 1576985 = 0.000509
0, 2, 0, 802 / 1576985 = 0.000509
0, 1, 2, 802 / 2102647 = 0.000381
0, 1, 1, 802 / 3153970 = 0.000254
0, 1, 0, 802 / 3153970 = 0.000254
0, 0, 2, 802 / 1576985 = 0.000509
0, 0, 1, 802 / 3153970 = 0.000254
4, 2, 6, 680 / 788493 = 0.000862
2, 2, 4, 675 / 1182739 = 0.000571

the best is up by 4s and 2s.

results:

so looking forward for more sixes, pick one of "99456", "97614", or "76788".  Try "408", and "408, 14", and "90, 90, 72".

we can recalculate quicker by using the pattern "4,2" and still get them all.

but wait, there's more:
what if we do all this again but start at the first B value instead of 1.

our first run has depth of 3, and breadth is 121, and a start of 1369 in sq-seq-finder.
54, 90, 24, 97 / 56330 = 0.001722
106, 78, 50, 70 / 40442 = 0.001731
120, 102, 114, 49 / 28165 = 0.001740
54, 84, 114, 66 / 37558 = 0.001757
54, 90, 108, 66 / 37555 = 0.001757
108, 114, 114, 50 / 28166 = 0.001775
54, 84, 30, 102 / 56331 = 0.001811
28, 104, 24, 116 / 60659 = 0.001912
54, 78, 102, 78 / 40439 = 0.001929
106, 26, 102, 85 / 40439 = 0.002102

234 is a mildly popular sum (106+26+102)
i keep seeing arithmetic progressions.  here we have 54 84 114.  is this a thing?

the best of the bunch is "106, 26, 102".

well we didn't do much better with a different starting point.

okay, let's go with depth=2 breadth = 2000 and see how that shakes out.

1432, 752, 13 / 2893 = 0.004494
1816, 1856, 8 / 1725 = 0.004638
1230, 1740, 10 / 2127 = 0.004701
1914, 1416, 9 / 1901 = 0.004734
1978, 1220, 10 / 1977 = 0.005058
1224, 1686, 11 / 2174 = 0.005060
1510, 1822, 10 / 1899 = 0.005266
1204, 1856, 11 / 2069 = 0.005317
1146, 1038, 16 / 2894 = 0.005529
1560, 1770, 11 / 1899 = 0.005793

well we did a little better here, but we only matched 11 (while the other matched 9).  i'd say it's worth a shot to try "1560, 1770".

okay let's do depth=1, and breadth is 100000

99657, 2 / 34 = 0.058824
99732, 2 / 34 = 0.058824
99737, 2 / 34 = 0.058824
99805, 2 / 34 = 0.058824
99930, 2 / 34 = 0.058824
99994, 2 / 34 = 0.058824
70005, 3 / 49 = 0.061224

well 6 percent is certainly high,  but does it pan out in the next 49?
not likely.

let's do depth=1, breadth is 100000, min hits of 10
336, 13 / 9390 = 0.001384
342, 13 / 9224 = 0.001409
408, 11 / 7735 = 0.001422
120, 39 / 26285 = 0.001484
276, 20 / 11432 = 0.001749
552, 10 / 5717 = 0.001749
556, 10 / 5676 = 0.001762
612, 10 / 5158 = 0.001939
432, 16 / 7307 = 0.002190
834, 10 / 3785 = 0.002642

nothing to see in this run.

so overall, looking forward for more sixes, pick one of "99456", "97614", or "76788", and then one of "99930", "99994", or "70005".  Try "408, 14", "90, 90, 72", "1560, 1770", and "106, 26, 102".

okay, let's do the first run again but sort on hits to see how it shakes out.

4, 2, 0, 802 / 1051312 = 0.000763
4, 1, 1, 802 / 1576967 = 0.000509
4, 0, 2, 802 / 1051312 = 0.000763
3, 1, 2, 802 / 1576968 = 0.000509
2, 2, 2, 802 / 1576968 = 0.000509
2, 2, 0, 802 / 1576968 = 0.000509
2, 1, 1, 802 / 2365451 = 0.000339
2, 0, 2, 802 / 1576968 = 0.000509
2, 0, 0, 802 / 1576968 = 0.000509
1, 3, 2, 802 / 1576968 = 0.000509
1, 2, 0, 802 / 2102624 = 0.000381
1, 1, 2, 802 / 2365452 = 0.000339
1, 1, 1, 802 / 3153935 = 0.000254
1, 1, 0, 802 / 3153935 = 0.000254
1, 0, 2, 802 / 2102624 = 0.000381
1, 0, 1, 802 / 3153935 = 0.000254
1, 0, 0, 802 / 3153935 = 0.000254
0, 4, 2, 802 / 1051312 = 0.000763
0, 2, 2, 802 / 1576968 = 0.000509
0, 2, 0, 802 / 1576968 = 0.000509
0, 1, 2, 802 / 2102624 = 0.000381
0, 1, 1, 802 / 3153935 = 0.000254
0, 1, 0, 802 / 3153935 = 0.000254
0, 0, 2, 802 / 1576968 = 0.000509
0, 0, 1, 802 / 3153935 = 0.000254
4, 2, 6, 680 / 788485 = 0.000862

no better than before. gotta go up by 4,2 to get them all.

this concludes our analysis of anticipating B values in 6:6 magic squares.

in order to get high value 6:6s we can amalgamate these prospective patterns together.
put the lower values in one run, and the higher values in another.

or if i really want to find out which pattern is particularly awesome, run them all separately (and then rehit some similar B values)

or do the work to track which B values we've used and then don't recalculate what we already have but that's a pain but saves a lot of time.

it might be interesting to try the values that are common to all of these patterns (if any.)

also we could consider running this test again but including all D values as B values.

we were hoping to find some grand pattern, and it didn't happen here.

try some of the patterns like so:

sq-seq --pattern="99456" 1 10000000000000000000000000000 | ./search-66
sq-seq --pattern="97614" 1 10000000000000000000000000000 | ./search-66
sq-seq --pattern="76788" 1 10000000000000000000000000000 | ./search-66
sq-seq --pattern="408,14" 1 10000000000000000000000000000 | ./search-66
sq-seq --pattern="90,90,72" 1 10000000000000000000000000000 | ./search-66
sq-seq --pattern="408" 1 10000000000000000000000000000 | ./search-66

sq-seq --pattern="99930" 1369 10000000000000000000000000000 | ./search-66
sq-seq --pattern="99994" 1369 10000000000000000000000000000 | ./search-66
sq-seq --pattern="70005" 1369 10000000000000000000000000000 | ./search-66
sq-seq --pattern="1560,1770" 1369 10000000000000000000000000000 | ./search-66
sq-seq --pattern="106,26,102" 1369 10000000000000000000000000000 | ./search-66
sq-seq --pattern="834" 1369 10000000000000000000000000000 | ./search-66
*/
