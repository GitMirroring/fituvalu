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
#include <math.h>
#include <argp.h>
#include <unistd.h>
#include <fcntl.h>
#include <string.h>
#include <gmp.h>
#include <pthread.h>
#include "magicsquareutil.h"


struct fv_app_morgenstern_search_type_5678_t;
static int
no_filter (mpz_t a[3][3], int num)
{
  return 1;
}
struct fv_app_morgenstern_search_type_5678_t
{
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int inmem;
  FILE *infile;
  int in_binary;
  int filter_num_squares;
  int num_args;
  mpz_t max;
  int (*filter_square5) (mpz_t a[3][3],int);
  int (*filter_square6) (mpz_t a[3][3],int);
  int (*filter_square7) (mpz_t a[3][3],int);
  int (*filter_square8) (mpz_t a[3][3],int);
  FILE *out;
  int threads;
  pthread_mutex_t display_lock;
};

static int
filter5 (mpz_t a[3][3], int num_squares)
{

  if (!is_distinct (a))
    return 0;
  int count = 5;
  if (count >= num_squares)
    return 1;
  if (mpz_perfect_square_p (a[0][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }

  if (mpz_perfect_square_p (a[1][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[2][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[2][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

static int
filter6 (mpz_t a[3][3], int num_squares)
{
  if (!is_distinct (a))
    return 0;
  int count = 5;
  if (count >= num_squares)
    return 1;
  if (mpz_perfect_square_p (a[0][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[2][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

static int
filter7 (mpz_t a[3][3], int num_squares)
{
  if (!is_distinct (a))
    return 0;
  int count = 5;
  if (count >= num_squares)
    return 1;
  if (mpz_perfect_square_p (a[0][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[2][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

static int
filter8 (mpz_t a[3][3], int num_squares)
{
  if (!is_distinct (a))
    return 0;
  int count = 5;
  if (count >= num_squares)
    return 1;
  if (mpz_perfect_square_p (a[0][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][0]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[1][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  if (mpz_perfect_square_p (a[2][2]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

struct per_thread_data_t
{
  mpz_t a[3][3];
  mpz_t x1, _y1, z1, m12, n12, x2, y2, z2, m22, n22,
        yx1dif, yx1sum, yx2dif, yx2sum;
};

void *
per_thread_init()
{
  struct per_thread_data_t *pt;
  pt = (struct per_thread_data_t*) malloc (sizeof (struct per_thread_data_t));
  memset (pt, 0, sizeof (struct per_thread_data_t));
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (pt->a[i][j]);
  mpz_inits (pt->x1, pt->_y1, pt->z1, pt->m12, pt->n12, pt->x2, pt->y2, pt->z2,
             pt->m22, pt->n22, pt->yx1dif, pt->yx1sum, pt->yx2dif, pt->yx2sum,
	     NULL);
  return pt;
}

void
per_thread_destroy (void *p)
{
  struct per_thread_data_t *pt = (struct per_thread_data_t *)p;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (pt->a[i][j]);
  mpz_clears (pt->x1, pt->_y1, pt->z1, pt->m12, pt->n12, pt->x2, pt->y2,
	      pt->z2, pt->m22, pt->n22, pt->yx1dif, pt->yx1sum, pt->yx2dif,
	      pt->yx2sum, NULL);
}

static void
search_type_5678 (mpz_t m1, mpz_t n1, mpz_t m2, mpz_t n2, void *data, void *p)
{
  struct per_thread_data_t *pt = (struct per_thread_data_t *)p;
  struct fv_app_morgenstern_search_type_5678_t *app = (struct fv_app_morgenstern_search_type_5678_t *) data;
  //fprintf (stderr, "m1: ");
  //display_textual_number_no_newline (m1, stderr);
  //fprintf (stderr, " n1: ");
  //display_textual_number_no_newline (n1, stderr);
  //fprintf (stderr, " m2: ");
  //display_textual_number_no_newline (m2, stderr);
  //fprintf (stderr, " n2: ");
  //display_textual_number_no_newline (n2, stderr);
  //fprintf (stderr, "\n");
  //where X1 = 2*m1*n1,  Y1 = m1^2-n1^2,  Z1 = m1^2+n1^2,
  mpz_set (pt->x1, m1);
  mpz_mul (pt->x1, pt->x1, n1);
  mpz_mul_ui (pt->x1, pt->x1, 2);

  mpz_set (pt->m12, m1);
  mpz_mul (pt->m12, pt->m12, m1);

  mpz_set (pt->n12, n1);
  mpz_mul (pt->n12, pt->n12, n1);

  mpz_sub (pt->_y1, pt->m12, pt->n12);

  mpz_add (pt->z1, pt->m12, pt->n12);

  mpz_sub (pt->yx1dif, pt->_y1, pt->x1);

  mpz_add (pt->yx1sum, pt->_y1, pt->x1);

  // where X2 = 2*m2*n2,  Y2 = m2^2-n2^2,  Z2 = m2^2+n2^2,
  mpz_set (pt->x2, m2);
  mpz_mul (pt->x2, pt->x2, n2);
  mpz_mul_ui (pt->x2, pt->x2, 2);

  mpz_set (pt->m22, m2);
  mpz_mul (pt->m22, pt->m22, m2);

  mpz_set (pt->n22, n2);
  mpz_mul (pt->n22, pt->n22, n2);

  mpz_sub (pt->y2, pt->m22, pt->n22);

  mpz_add (pt->z2, pt->m22, pt->n22);

  mpz_sub (pt->yx2dif, pt->y2, pt->x2);

  mpz_add (pt->yx2sum, pt->y2, pt->x2);

/*
   -----------
    A^2  -  C^2
    D^2  -  F^2
     -  H^2  - 
    -----------
         5     
*/
 // A = Z1 * YX2sum;
 // F = YX1dif * YX2sum;
 // H = YX1sum * YX2sum;
 // C = YX1sum * Z2;
 // D = YX1sum * YX2dif;
  mpz_mul (pt->a[0][0], pt->z1, pt->yx2sum);
  mpz_mul (pt->a[0][0], pt->a[0][0], pt->a[0][0]);

  mpz_mul (pt->a[1][2], pt->yx1dif, pt->yx2sum);
  mpz_mul (pt->a[1][2], pt->a[1][2], pt->a[1][2]);

  mpz_mul (pt->a[2][1], pt->yx1sum, pt->yx2sum);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);

  mpz_mul (pt->a[0][2], pt->yx1sum, pt->z2);
  mpz_mul (pt->a[0][2], pt->a[0][2], pt->a[0][2]);

  mpz_mul (pt->a[1][0], pt->yx1sum, pt->yx2dif);
  mpz_mul (pt->a[1][0], pt->a[1][0], pt->a[1][0]);

  // B^2 = D^2 + F^2 - H^2;
  // G^2 = C^2 + F^2 - H^2;
  // I^2 = D^2 + A^2 - H^2;
  // E^2 = G^2 + I^2 - B^2;
  mpz_add (pt->a[0][1], pt->a[1][0], pt->a[1][2]);
  mpz_sub (pt->a[0][1], pt->a[0][1], pt->a[2][1]);

  mpz_add (pt->a[2][0], pt->a[0][2], pt->a[1][2]);
  mpz_sub (pt->a[2][0], pt->a[2][0], pt->a[2][1]);

  mpz_add (pt->a[2][2], pt->a[1][0], pt->a[0][0]);
  mpz_sub (pt->a[2][2], pt->a[2][2], pt->a[2][1]);

  mpz_add (pt->a[1][1], pt->a[2][0], pt->a[2][2]);
  mpz_sub (pt->a[1][1], pt->a[1][1], pt->a[0][1]);

  if (app->filter_square5 (pt->a, app->filter_num_squares))
    {
      if (app->threads > 1)
        pthread_mutex_lock(&app->display_lock);
      app->display_square (pt->a, app->out);
      if (app->threads > 1)
        pthread_mutex_unlock(&app->display_lock);
    }

/*
    -----------
    A^2 B^2  - 
     -   -  F^2
    G^2 H^2  - 
    -----------
         6     
*/
  // G = Z1 * YX2dif;
  // B = YX1dif * YX2dif;
  // F = YX1sum * YX2dif;
  // A = YX1sum * Z2;
  // H = Yx1sum * YX2sum;
  mpz_mul (pt->a[2][0], pt->z1, pt->yx2dif);
  mpz_mul (pt->a[2][0], pt->a[2][0], pt->a[2][0]);

  mpz_mul (pt->a[0][1], pt->yx1dif, pt->yx2dif);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);

  mpz_mul (pt->a[1][2], pt->yx1sum, pt->yx2dif);
  mpz_mul (pt->a[1][2], pt->a[1][2], pt->a[1][2]);

  mpz_mul (pt->a[0][0], pt->yx1sum, pt->z2);
  mpz_mul (pt->a[0][0], pt->a[0][0], pt->a[0][0]);

  mpz_mul (pt->a[2][1], pt->yx1sum, pt->yx2sum);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);

  // I^2 = B^2 + A^2 - F^2;
  // D^2 = B^2 + H^2 - F^2;
  // C^2 = H^2 + G^2 - F^2;
  // E^2 = C^2 + I^2 - D^2;
  mpz_add (pt->a[2][2], pt->a[0][1], pt->a[0][0]);
  mpz_sub (pt->a[2][2], pt->a[2][2], pt->a[1][2]);

  mpz_add (pt->a[1][0], pt->a[0][1], pt->a[2][1]);
  mpz_sub (pt->a[1][0], pt->a[1][0], pt->a[1][2]);

  mpz_add (pt->a[0][2], pt->a[2][1], pt->a[2][0]);
  mpz_sub (pt->a[0][2], pt->a[0][2], pt->a[1][2]);

  mpz_add (pt->a[1][1], pt->a[0][2], pt->a[2][2]);
  mpz_sub (pt->a[1][1], pt->a[1][1], pt->a[1][0]);

  if (app->filter_square6 (pt->a, app->filter_num_squares))
    {
      if (app->threads > 1)
        pthread_mutex_lock(&app->display_lock);
      app->display_square (pt->a, app->out);
      if (app->threads > 1)
        pthread_mutex_unlock(&app->display_lock);
    }

/*
    -----------
     -  B^2 C^2
    D^2  -   - 
     -  H^2 I^2
    -----------
         6     
*/
  // I = Z2 * YX1dif;
  // B = YX2dif * YX1dif;
  // D = YX2sum * YX1dif;
  // C = YX2sum * Z1;
  // H = YX2sum * YX1sum;
  mpz_mul (pt->a[2][2], pt->z2, pt->yx1dif);
  mpz_mul (pt->a[2][2], pt->a[2][2], pt->a[2][2]);

  mpz_mul (pt->a[0][1], pt->yx2dif, pt->yx1dif);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);

  mpz_mul (pt->a[1][0], pt->yx2sum, pt->yx1dif);
  mpz_mul (pt->a[1][0], pt->a[1][0], pt->a[1][0]);

  mpz_mul (pt->a[0][2], pt->yx2sum, pt->z1);
  mpz_mul (pt->a[0][2], pt->a[0][2], pt->a[0][2]);

  mpz_mul (pt->a[2][1], pt->yx2sum, pt->yx1sum);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);

  // G^2 = B^2 + C^2 - D^2;
  // F^2 = B^2 + H^2 - D^2;
  // A^2 = H^2 + I^2 - D^2;
  // E^2 = A^2 + G^2 - F^2;
  mpz_add (pt->a[2][0], pt->a[0][1], pt->a[0][2]);
  mpz_sub (pt->a[2][0], pt->a[2][0], pt->a[1][0]);

  mpz_add (pt->a[1][2], pt->a[0][1], pt->a[2][1]);
  mpz_sub (pt->a[1][2], pt->a[1][2], pt->a[1][0]);

  mpz_add (pt->a[0][0], pt->a[2][1], pt->a[2][2]);
  mpz_sub (pt->a[0][0], pt->a[0][0], pt->a[1][0]);

  mpz_add (pt->a[1][1], pt->a[0][0], pt->a[2][0]);
  mpz_sub (pt->a[1][1], pt->a[1][1], pt->a[1][2]);

  if (app->filter_square7 (pt->a, app->filter_num_squares))
    {
      if (app->threads > 1)
        pthread_mutex_lock(&app->display_lock);
      app->display_square (pt->a, app->out);
      if (app->threads > 1)
        pthread_mutex_unlock(&app->display_lock);
    }

/*
    -----------
     -  B^2 C^2
     -  E^2  - 
    G^2 H^2  - 
    -----------
         8     
*/
  // E = Z1 * Z2;
  // C = YX2sum * Z1;
  // G = YX2dif * Z1;
  // H = YX1sum * Z2;
  // B = YX1dif * Z2;
  mpz_mul (pt->a[1][1], pt->z1, pt->z2);
  mpz_mul (pt->a[1][1], pt->a[1][1], pt->a[1][1]);
  mpz_mul (pt->a[0][2], pt->yx2sum, pt->z1);
  mpz_mul (pt->a[0][2], pt->a[0][2], pt->a[0][2]);
  mpz_mul (pt->a[2][0], pt->yx2dif, pt->z1);
  mpz_mul (pt->a[2][0], pt->a[2][0], pt->a[2][0]);
  mpz_mul (pt->a[2][1], pt->yx1sum, pt->z2);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);
  mpz_mul (pt->a[0][1], pt->yx1dif, pt->z2);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);

  // A^2 = H^2 + E^2 - C^2;
  // F^2 = H^2 + G^2 - C^2;
  // D^2 = B^2 + C^2 - G^2;
  // I^2 = B^2 + E^2 - G^2;
  mpz_add (pt->a[0][0], pt->a[2][1], pt->a[1][1]);
  mpz_sub (pt->a[0][0], pt->a[0][0], pt->a[0][2]);
  mpz_add (pt->a[1][2], pt->a[2][1], pt->a[2][0]);
  mpz_sub (pt->a[1][2], pt->a[1][2], pt->a[0][2]);
  mpz_add (pt->a[1][0], pt->a[0][1], pt->a[0][2]);
  mpz_sub (pt->a[1][0], pt->a[1][0], pt->a[2][0]);
  mpz_add (pt->a[2][2], pt->a[0][1], pt->a[1][1]);
  mpz_sub (pt->a[2][2], pt->a[2][2], pt->a[2][0]);

  if (app->filter_square8 (pt->a, app->filter_num_squares))
    {
      if (app->threads > 1)
        pthread_mutex_lock(&app->display_lock);
      app->display_square (pt->a, app->out);
      if (app->threads > 1)
        pthread_mutex_unlock(&app->display_lock);
    }
}

int
fituvalu_morgenstern_search_type_5678 (struct fv_app_morgenstern_search_type_5678_t *app, FILE *in)
{
  if (app->in_binary)
    {
      if (app->inmem)
        morgenstern_search_dual_binary_mem (in, app->infile, search_type_5678,
                                            app->threads, per_thread_init, per_thread_destroy, app);
      else
        morgenstern_search_dual_binary (in, app->infile, search_type_5678,
                                        app->threads, per_thread_init, per_thread_destroy, app);
    }
  else
    {
      if (app->inmem)
        morgenstern_search_dual_mem (in, app->infile, search_type_5678,
                                     app->threads, per_thread_init, per_thread_destroy, app);
      else
        morgenstern_search_dual (in, app->infile, search_type_5678,
                                 app->threads, per_thread_init, per_thread_destroy, app);
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "filter", 'f', "NUM", 0, "Only show magic squares that have at least NUM perfect squares" },
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "mem", 'm', 0, 0, "Load numbers from FILE and stdin into memory"},
  { "threads", 't', "NUM", 0, "With -m, spread the work across NUM threads"},
  { 0 }
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_morgenstern_search_type_5678_t *app = (struct fv_app_morgenstern_search_type_5678_t *) state->input;
  switch (key)
    {
    case 't':
      app->threads = atoi (arg);
      break;
    case 'm':
      app->inmem = 1;
      break;
    case 'i':
      app->in_binary = 1;
      break;
    case 'f':
      app->filter_num_squares = atoi (arg);
      app->filter_square5 = filter5;
      app->filter_square6 = filter6;
      app->filter_square7 = filter7;
      app->filter_square8 = filter8;
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 1)
        argp_error (state, "too many arguments");
      else
        {
          if (access (arg, R_OK) == 0)
            {
              app->infile = fopen (arg, "r");
              app->num_args++;
            }
        }
      break;
    case ARGP_KEY_NO_ARGS:
      argp_error (state, "missing argument");
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    case ARGP_KEY_FINI:
      if (app->inmem && !app->infile)
        argp_error (state, "-m must be used with FILE specified as argument");
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "FILE",
  "Generate 3x3 magic squares with 5 perfect squares or more by creating two arithmetic progressions of three perfect squares with the smallest value in common.\vThe standard input provides the parametric \"MN\" values -- two values per record to assist in the transformation.  Use the \"seq-morgenstern-mn\" program to provide this data on the standard input.  Morgenstern type 5, 6, 7 and 8 squares are searched for with 5 perfect squares in the following configurations:\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|  A^2  |       |  C^2  |    |  A^2  |  B^2  |       |\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|  D^2  |       |  F^2  |    |       |       |  F^2  |\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|       |  H^2  |       |    |  G^2  |  H^2  |       |\n\
+-------+-------+-------+    +-------+-------+-------+\n\
\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|       |  B^2  |  C^2  |    |       |  B^2  |  C^2  |\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|  D^2  |       |       |    |       |  E^2  |       |\n\
+-------+-------+-------+    +-------+-------+-------+\n\
|       |  H^2  |  I^2  |    |  G^2  |  H^2  |       |\n\
+-------+-------+-------+    +-------+-------+-------+",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_morgenstern_search_type_5678_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_record;
  app.filter_square5 = no_filter;
  app.filter_square6 = no_filter;
  app.filter_square7 = no_filter;
  app.filter_square8 = no_filter;
  app.out = stdout;
  app.threads = 1;
  pthread_mutex_init (&app.display_lock, NULL);
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_morgenstern_search_type_5678 (&app, stdin);
}
