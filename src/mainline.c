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

enum generation_enum_t
{
  GENERATE_61,
  GENERATE_64,
  GENERATE_65,
  GENERATE_67,
  GENERATE_68,
  GENERATE_610,
  GENERATE_612,
  GENERATE_615B,
  GENERATE_616,
  GENERATE_MAX
};

struct fv_app_mainline_t
{
  int quiet;
  int nearest;
  char *finish_file;
  int numargs;
  FILE *out;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int threads;
  mpz_t num;
  mpz_t root;
  int flip;
  int count;
  int max_count;
  int generate[GENERATE_MAX];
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

struct rec {
  mpz_t p[3];
  mpz_t diff;
};

static void calculate_progressions (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3], void (*func)(struct fv_app_mainline_t*, mpz_t *, mpz_t, mpz_t *b, mpz_t (*s)[3][3]))
{
  int found_gcd = 0;
  struct rec *progressions = NULL;
  int num_progressions = 0;

  mpz_t mn, twomn, m, n, ntwo, i, iroot, diff, limit, root, gcd;
  mpz_inits (mn, twomn, m, n, ntwo, i, iroot, diff, limit, root, gcd, NULL);
  mpz_cdiv_q_ui (limit, progression[1], 2);
  mpz_set_ui (i, 1);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, progression[1], i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (m, iroot);
          mpz_sqrt (n, diff);
          mpz_mul (mn, m, n);
          mpz_add (twomn, mn, mn);
          mpz_sub (progression[0], progression[1], twomn);
          mpz_add (progression[2], progression[1], twomn);

          if (!found_gcd)
            {
              mpz_gcd (gcd, progression[0], progression[1]);
              mpz_gcd (gcd, gcd, progression[2]);
              if (mpz_cmp_ui (gcd, 1) == 0)
                found_gcd = 1;
            }
          progressions =
            realloc (progressions,
                     sizeof (struct rec) * (num_progressions + 1));
          struct rec *rec = &progressions[num_progressions];
          mpz_init_set (rec->p[0], progression[0]);
          mpz_init_set (rec->p[1], progression[1]);
          mpz_init_set (rec->p[2], progression[2]);
          mpz_init_set (rec->diff, twomn);
          num_progressions++;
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

  //if just one of our progressions have a greatest common divisor of 1
  //we do them all, even the ones that are multiples.
  if (found_gcd)
    {
      for (int j = 0; j < num_progressions; j++)
        {
          struct rec *rec = &progressions[j];
          func (app, rec->p, rec->diff, b, s); //calls handle_progression
        }
    }
  for (int j = 0; j < num_progressions; j++)
    {
      struct rec *rec = &progressions[j];
      mpz_clears (rec->p[0], rec->p[1], rec->p[2], rec->diff, NULL);
    }
  free (progressions);

  mpz_clears (mn, twomn, m, n, ntwo, i, iroot, diff, limit, root, gcd, NULL);
  return;
}

static void
generate_67_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, diff, sum, p;
  mpz_inits (i, iroot, diff, sum, p, NULL);
  mpz_set (i, progression[0]);
  mpz_sqrt (iroot, i);

  //decrement once
  mpz_sub_ui (iroot, iroot, 1);
  mpz_sub (i, i, iroot);
  mpz_sub (i, i, iroot);
  mpz_sub_ui (i, i, 1);

  while (1)
    {

      mpz_sub (diff, i, match);
      if (mpz_cmp_ui (diff, 0) < 0)
        break;
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
            {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
            }
        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
    }
  mpz_clears (i, iroot, diff, sum, p, NULL);
}

static void
generate_64_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, diff, sum, p;
  mpz_inits (i, iroot, diff, sum, p, NULL);
  mpz_set (i, progression[2]);
  mpz_sqrt (iroot, i);

  //decrement once
  mpz_sub_ui (iroot, iroot, 1);
  mpz_sub (i, i, iroot);
  mpz_sub (i, i, iroot);
  mpz_sub_ui (i, i, 1);

  while (1)
    {

      mpz_sub (diff, i, match);
      if (mpz_cmp_ui (diff, 0) < 0)
        break;
      if (mpz_perfect_square_p (diff))
        {
          //okay generate the magic square!
          mpz_set (b[0], i);
          mpz_set (b[1], diff);

          mpz_add (sum, b[0], b[1]);
          mpz_sub ((*s)[2][0], b[1], match);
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

          int show = 0;
          //check the other 4 values for a square number
          // (all we need is one)
          if (mpz_perfect_square_p ((*s)[2][0]))
            {
              show = 1;
              /*
               this is a magic square of type 6:13.
               you might think we'd get a corresponding 6:2 square here
               for free, but you'd be wrong.  we only get near-magic squares
               with one diagonal not magic.

               in testing, no magic scissor squares were generated otherwise
               we'd go to the trouble of making them here.

               see the scissor-square program.
               */
            }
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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_sub_ui (iroot, iroot, 1);
      mpz_sub (i, i, iroot);
      mpz_sub (i, i, iroot);
      mpz_sub_ui (i, i, 1);
    }
  mpz_clears (i, iroot, diff, sum, p, NULL);
}

static void
generate_615b_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, diff2, max, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, diff2, max, sum, p, NULL);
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
      mpz_sub (diff2, i, progression[0]);
      mpz_add (diff, i, diff2);
      if (mpz_cmp (i, max) > 0)
        break;
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, diff2, max, sum, p, NULL);
}

static void
generate_610_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, k, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, k, sum, p, NULL);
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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, k, sum, p, NULL);
}

static void
generate_68_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, diff2, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, diff2, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, progression[0]) > 0)
        break;

      mpz_sub (diff2, progression[0], i);
      mpz_add (diff, progression[0], diff2);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);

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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, diff2, sum, p, NULL);
}

static void
generate_616_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, match) > 0)
        break;

      mpz_add (diff, match, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, sum, p, NULL);
}

static void
generate_612_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, match) > 0)
        break;

      mpz_add (diff, match, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
                    {
                      pthread_mutex_lock (&display_lock);
                      app->display_square (*s, app->out);
                      //fflush (app->out);
                      pthread_mutex_unlock (&display_lock);
                    }
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, sum, p, NULL);
}

static void
generate_61_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  while (1)
    {
      if (mpz_cmp (i, match) > 0)
        break;

      mpz_add (diff, match, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, sum, p, NULL);
}

static void
generate_65_squares (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t match, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t i, iroot, j, jroot, diff, limit, sum, p;
  mpz_inits (i, iroot, j, jroot, diff, limit, sum, p, NULL);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  mpz_mul_ui (limit, progression[1], 2);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_add (diff, match, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_set (b[0], i);
          mpz_set (b[1], diff);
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
              //get rid of non-magic here.
              if (mpz_cmp ((*s)[1][1], (*s)[0][0]) != 0 &&
                  mpz_cmp ((*s)[1][1], (*s)[0][2]) != 0)
                {
                  pthread_mutex_lock (&display_lock);
                  app->display_square (*s, app->out);
                  //fflush (app->out);
                  pthread_mutex_unlock (&display_lock);
                }
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, j, jroot, diff, limit, sum, p, NULL);
  return;
}

static void
handle_progression (struct fv_app_mainline_t *app, mpz_t *progression, mpz_t diff, mpz_t *b, mpz_t (*s)[3][3])
{
  mpz_t twodiff;
  mpz_init (twodiff);
  mpz_add (twodiff, diff, diff);
  if (app->generate[GENERATE_64])
    generate_64_squares (app, progression, diff, b, s);
  if (app->generate[GENERATE_67])
    generate_67_squares (app, progression, diff, b, s);
  if (app->generate[GENERATE_65])
    generate_65_squares (app, progression, diff, b, s);
  if (app->generate[GENERATE_61])
    generate_61_squares (app, progression, twodiff, b, s);
  if (app->generate[GENERATE_612])
    generate_612_squares (app, progression, twodiff, b, s);
  if (app->generate[GENERATE_616])
    generate_616_squares (app, progression, twodiff, b, s);
  if (app->generate[GENERATE_68])
    generate_68_squares (app, progression, b, s);
  if (app->generate[GENERATE_610])
    generate_610_squares (app, progression, b, s);
  if (app->generate[GENERATE_615B])
    generate_615b_squares (app, progression, b, s);
  mpz_clear (twodiff);
  return;
}

static void*
process_perfect_square (void *arg)
{
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_mainline_t *app =
    (struct fv_app_mainline_t *) param->data;
  mpz_t progression[3];
  mpz_t b[2];
  mpz_t s[3][3];

  for (int i = 0; i < 3; i++)
    mpz_init (progression[i]);
  for (int j = 0; j < 3; j++)
    for (int k = 0; k < 3; k++)
      mpz_init (s[j][k]);
  for (int j = 0; j < 2; j++)
    mpz_init (b[j]);
  while (1)
    {
      //go get the next perfect square to work on (app->num)
      pthread_mutex_lock (&read_lock);
      int incr = app->flip ? 8 : 4;
      app->flip = !app->flip;
      for (int j = 0; j < incr; j++)
        {
          mpz_add (app->num, app->num, app->root);
          mpz_add (app->num, app->num, app->root);
          mpz_add_ui (app->num, app->num, 1);
          mpz_add_ui (app->root, app->root, 1);
        }

      if (app->max_count)
        app->count++;
      //display_textual_number (&app->num, stdout);
      mpz_set (progression[1], app->num);
      pthread_mutex_unlock (&read_lock);

      if (app->count > app->max_count)
        break;

      //get all of the three square progressions, and search for magic squares
      //b is space for the 2 values we're cycling through later on.
      //it equates to Y1 and Y2 in the --help.
      calculate_progressions (app, progression, b, &s, handle_progression);
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);

  for (int i = 0; i < 2; i++)
    mpz_clear (b[i]);

  for (int i = 0; i < 3; i++)
    mpz_clear (progression[i]);
  return NULL;
}

int
fituvalu_mainline (struct fv_app_mainline_t *app)
{
  run_threads (app, app->threads, process_perfect_square);
  if (app->finish_file)
    {
      FILE *fp = fopen (app->finish_file, "w");
      if (fp)
        {
          /*
          int incr = app->flip ? 8 : 4;
          app->flip = !app->flip;
          for (int j = 0; j < incr; j++)
            {
              mpz_add (app->num, app->num, app->root);
              mpz_add (app->num, app->num, app->root);
              mpz_add_ui (app->num, app->num, 1);
              mpz_add_ui (app->root, app->root, 1);
            }
            */
          display_textual_number_no_newline (app->num, fp);
          fprintf (fp, " %d\n", app->flip);
          fclose (fp);
        }
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "quiet", 'q', 0, 0, "Don't display any warnings or diagnostics"},
  { "nearest", 'n', 0, 0, "Use the nearest suitable square to START"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "threads", 't', "NUM", 0, "Spread the work across NUM threads"},
  { "generate", OPT_GENERATE, "TYPE[,TYPE]", 0, "Only search for magic squares of the given TYPEs"},
  { "finish", 'f', "FILE", 0, "At exit put the next START and FLIP in FILE", 0},
  { 0 }
};

static int
parse_generation_string (struct argp_state *state, char *str)
{
  struct fv_app_mainline_t *app = (struct fv_app_mainline_t *) state->input;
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
      if (strcmp (s, "6:4") == 0)
        app->generate[GENERATE_64] = 1;
      else if (strcmp (s, "6:7") == 0)
        app->generate[GENERATE_67] = 1;
      else if (strcmp (s, "6:5") == 0)
        app->generate[GENERATE_65] = 1;
      else if (strcmp (s, "6:1") == 0)
        app->generate[GENERATE_61] = 1;
      else if (strcmp (s, "6:12") == 0)
        app->generate[GENERATE_612] = 1;
      else if (strcmp (s, "6:16") == 0)
        app->generate[GENERATE_616] = 1;
      else if (strcmp (s, "6:8") == 0)
        app->generate[GENERATE_68] = 1;
      else if (strcmp (s, "6:10") == 0)
        app->generate[GENERATE_610] = 1;
      else if (strcmp (s, "6:15b") == 0)
        app->generate[GENERATE_615B] = 1;
      else
        argp_error (state, "invalid square type '%s'", s);
      free (s);
    }
  fclose (fp);
  return 1;
}

static int
has_num_gcd (mpz_t num, int match)
{
  int found = 0;
  mpz_t i, iroot, diff, limit, diffroot, mn, twomn, p[3], gcd;
  mpz_inits (i, iroot, diff, limit, diffroot, mn, twomn, p[0], p[1], p[2], gcd, NULL);
  mpz_cdiv_q_ui (limit, num, 2);
  mpz_set_ui (i, 4);
  mpz_set_ui (iroot, 2);
  mpz_set (p[1], num);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, num, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_sqrt (diffroot, diff);
          //okay make the progression and check gcd is 1

          mpz_mul (mn, iroot, diffroot);
          mpz_mul_ui (twomn, mn, 2);
          mpz_sub (p[0], p[1], twomn);
          mpz_gcd (gcd, p[0], p[1]);
            {
              mpz_add (p[2], p[1], twomn);
              mpz_gcd (gcd, gcd, p[2]);
              int ret = mpz_cmp_ui (gcd, 1) == 0;
              if (ret)
                found++;
              if (found >= match)
                break;
            }
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, diff, limit, diffroot, mn, twomn, p[0], p[1], p[2], gcd, NULL);
  return found == match;
}

static int
count_forward (mpz_t num, int flip, int max)
{
  int incr;
  int flipflop = flip;
  mpz_t i, root;
  mpz_inits (i, root, NULL);

  mpz_set (i, num);
  mpz_sqrt (root, i);
  if (mpz_cmp_ui (root, 0) == 0)
    mpz_add_ui (root, root, 1);
  mpz_mul (i, root, root);

  int count = has_num_gcd (i, 1);

  for (int j = 0; j < max; j++)
    {
      if (flipflop)
        incr = 8;
      else
        incr = 4;
      flipflop = !flipflop;
      for (int j = 0; j < incr; j++)
        {
          mpz_add (i, i, root);
          mpz_add (i, i, root);
          mpz_add_ui (i, i, 1);
          mpz_add_ui (root, root, 1);
        }
      if (has_num_gcd (i, 1))
        count++;
    }
  mpz_clears (i, root, NULL);
  return count;
}

static int
calc_flip_flop (mpz_t num)
{
  int one = count_forward (num, 1, 7);
  int zero = count_forward (num, 0, 7);
  if (one > zero)
    return 1;
  else
    return 0;
}

static void
calculate_nearest (struct argp_state *state, char *arg)
{
  struct fv_app_mainline_t *app = (struct fv_app_mainline_t *) state->input;
  mpz_t root, i, r, start;
  mpz_inits (root, i, r, start, NULL);
  mpz_set_str (i, arg, 10);
  mpz_sqrt (root, i);
  mpz_mul (i, root, root);

  // step 1, zip forward to a square ending in 1, 5, or 9.
  while (mpz_cmp_ui (r, 1) != 0 &&
         mpz_cmp_ui (r, 5) != 0 &&
         mpz_cmp_ui (r, 9) != 0)
    {
      mpz_add (i, i, root);
      mpz_add (i, i, root);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (root, root, 1);
      mpz_mod_ui (r, i, 10);
    }
  mpz_set (start, i);
  //printf ("okay starting at ");
  //display_textual_number (&start, stdout);

  int results[8][2];
  mpz_t idx[8];
  for (int j = 0; j < 8; j++)
    {
      mpz_init (idx[j]);
      results[j][0] = 0;
      results[j][1] = 0;
    }

  // step 2, follow the main sequence forward from 8 consecutive starting
  // points, and see how many have 3sq progressions that have a greatest
  // common divisor of 1.
  // we don't know which flip we are, so we try both.
  // this part should be done in 8 threads
  for (int j = 0; j < 8; j++)
    {
      mpz_set (idx[j], i);
      mpz_mod_ui (r, i, 10);
      if (mpz_cmp_ui (r, 1) == 0 ||
          mpz_cmp_ui (r, 5) == 0 ||
          mpz_cmp_ui (r, 9) == 0)
        {
          results[j][0] = count_forward (i, 0, 7);
          results[j][1] = count_forward (i, 1, 7);
        }
      mpz_add (i, i, root);
      mpz_add (i, i, root);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (root, root, 1);
    }
  int max_one = 0;
  int max_one_idx = -1;
  int max_zero = 0;
  int max_zero_idx = -1;
  // step 3, look for the winning pattern
  for (int j = 0; j < 8; j++)
    {
      mpz_mod_ui (r, i, 10);
      if (mpz_cmp_ui (r, 1) == 0 ||
          mpz_cmp_ui (r, 5) == 0 ||
          mpz_cmp_ui (r, 9) == 0)
        {
          if (results[j][0] > max_zero)
            {
              max_zero = results[j][0];
              max_zero_idx = j;
            }
          if (results[j][1] > max_one)
            {
              max_one = results[j][1];
              max_one_idx = j;
            }
        }
    }

  /*
  for (int j = 0; j < 8; j++)
    printf ("%d, %d\n", results[j][0], results[j][1]);
    */

  // step 4, zip to it
  int flip = 0;
  int incr = 0;
  if (max_one > max_zero)
    {
      flip = 1;
      incr = max_one_idx;
    }
  else
    {
      flip = 0;
      incr = max_zero_idx;
    }

  mpz_set (app->num, idx[incr]);
  app->flip = flip;
  mpz_clears (root, i, r, NULL);
  if (!app->quiet)
    {
      fprintf (stderr, "Using ");
      display_textual_number_no_newline (app->num, stderr);
      fprintf (stderr, " %d\n", app->flip);
    }
  for (int j = 0; j < 8; j++)
    mpz_clear (idx[j]);
  return;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_mainline_t *app = (struct fv_app_mainline_t *) state->input;
  switch (key)
    {
    case 'q':
      app->quiet = 1;
      break;
    case 'n':
      app->nearest = 1;
      break;
    case 'f':
        {
          FILE *fp = fopen (arg, "w");
          if (!fp)
            argp_error (state, "could not open `%s' for writing", arg);
          app->finish_file = arg;
          fclose (fp);
        }
      break;
    case OPT_GENERATE:
      parse_generation_string (state, arg);
      break;
    case 't':
      app->threads = atoi (arg);
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      break;
    case ARGP_KEY_ARG:
      app->numargs++;
      if (app->numargs > 3)
        argp_error (state, "too many arguments");
      else if (app->numargs == 3)
        app->max_count = atoi (arg);
      else if (app->numargs == 2)
        {
          if (!app->nearest)
            {
              app->flip = atoi (arg);
              if (app->flip < 0 || app->flip > 1)
                {
                  app->flip = calc_flip_flop (app->num);
                  if (!app->quiet)
                    fprintf (stderr, "Using flip of %d\n", app->flip);
                }
            }
        }
      else if (app->numargs == 1)
        {
          if (app->nearest)
            calculate_nearest (state, arg);
          else
            mpz_set_str (app->num, arg, 10);
        }
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      mpz_init_set_ui (app->num, 1);
      mpz_init (app->root);
      app->flip = 0;
      break;
    case ARGP_KEY_FINI:
      if (app->numargs == 1)
        {
          app->max_count = mpz_get_ui (app->num);
          mpz_set_ui (app->num, 1);
        }
      mpz_sqrt (app->root, app->num);
      if (mpz_cmp_ui (app->root, 0) == 0)
        mpz_add_ui (app->root, app->root, 1);
      mpz_mul (app->num, app->root, app->root);
        {
          int generate[GENERATE_MAX];
          memset (generate, 0, sizeof (generate));
          if (memcmp (generate, app->generate, sizeof (generate)) == 0)
            {
              for (int i = 0; i < GENERATE_MAX; i++)
                app->generate[i] = 1;
            }
        }
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "START FLIP [COUNT]\n[COUNT]",
  "Generate 3x3 magic squares with 6 perfect squares or more by calculating a sequence of COUNT perfect squares that are suitable for making sequences of three square progressions.  For each progression of three squares we search for magic squares of the following types: 6:1, 6:4, 6:5, 6:7, 6:8, 6:10, 6:12, 6:15, and 6:16, but also inadvertently we find magic squares of the forms: 6:2, 6:11, 6:13, and 6:14."
    "\vSuitable values for --generate are: 6:1, 6:4, 6:5, 6:7, 6:8, 6:10, 6:12, 6:15b, and 6:16.  Using a value of -1 for FLIP will autodetect it", 0
};

int
main (int argc, char **argv)
{
  struct fv_app_mainline_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_record;
  app.out = stdout;
  app.threads = 1;
  argp_parse (&argp, argc, argv, 0, 0, &app);

  return fituvalu_mainline (&app);
}
