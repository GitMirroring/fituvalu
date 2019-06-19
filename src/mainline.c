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

  
pthread_mutex_t read_lock = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t display_lock = PTHREAD_MUTEX_INITIALIZER;

struct fv_app_mainline_t
{
  int numargs;
  FILE *out;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int threads;
  mpz_t num;
  mpz_t root;
  mpz_t stop;
  int flip;
  int count;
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
  //generate_64_squares (app, progression, diff, b, s);
  generate_65_squares (app, progression, diff, b, s);
  mpz_add (twodiff, diff, diff);
  generate_61_squares (app, progression, twodiff, b, s);
  generate_612_squares (app, progression, twodiff, b, s);
  generate_616_squares (app, progression, twodiff, b, s);
  mpz_clear (twodiff);
  generate_68_squares (app, progression, b, s);
  generate_610_squares (app, progression, b, s);
  generate_615b_squares (app, progression, b, s);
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

  int check_stop = mpz_cmp_ui (app->stop, 0) != 0;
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

      //display_textual_number (&app->num, stdout);
      mpz_set (progression[1], app->num);
      pthread_mutex_unlock (&read_lock);

      if (check_stop)
        {
          if (mpz_cmp (progression[1], app->stop) > 0)
            break;
        }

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
  return 0;
}

static struct argp_option
options[] =
{
  { "stop", 'S', "NUM", OPTION_HIDDEN, "Stop at NUM"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "threads", 't', "NUM", 0, "With -m, spread the work across NUM threads"},
  { 0 }
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_mainline_t *app = (struct fv_app_mainline_t *) state->input;
  switch (key)
    {
    case 'S':
      mpz_set_str (app->stop, arg, 10);
      break;
    case 't':
      app->threads = atoi (arg);
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      break;
    case ARGP_KEY_ARG:
      app->numargs++;
      if (app->numargs > 2)
        argp_error (state, "too many arguments");
      else if (app->numargs == 2)
        app->flip = atoi (arg);
      else if (app->numargs == 1)
        mpz_set_str (app->num, arg, 10);
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      mpz_init_set_ui (app->num, 1);
      mpz_init (app->root);
      mpz_init_set_ui (app->stop, 0);
      app->flip = 0;
      break;
    case ARGP_KEY_FINI:
      mpz_sqrt (app->root, app->num);
      if (mpz_cmp_ui (app->root, 0) == 0)
        mpz_add_ui (app->root, app->root, 1);
      mpz_mul (app->num, app->root, app->root);
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "[START FLIP]",
  "Generate 3x3 magic squares with 6 perfect squares or more by generating a sequence of perfect squares that are suitable for making three square progressions.  For each three square progression generated we search for magic squares of the form 6:4 and 6:5, but also inadvertently 6:7, 6:8, 6:10 and 6:13.\v\
  +------+------+------+   +------+------+------+\n\
  |  X2  |      |  Y1  |   |      |  X3  |  Y1  |\n\
  +------+------+------+   +------+------+------+\n\
  |      |  Y2  |  X1  |   |      |  X2  |      |\n\
  +------+------+------+   +------+------+------+\n\
  |      |  X3  |      |   |      |  X1  |  Y2  |\n\
  +------+------+------+   +------+------+------+\
", 0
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
