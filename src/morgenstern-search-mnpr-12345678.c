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
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <gmp.h>
#include <pthread.h>
#include "magicsquareutil.h"


struct fv_app_morgenstern_search_mnpr_12345678_t;
static int
no_filter (mpz_t a[3][3], int num)
{
  return 1;
}

struct fv_app_morgenstern_search_mnpr_12345678_t
{
  FILE *out;
  FILE *infile;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  void (*dump_record) (mpz_t *, FILE *out);
  int (*read_record) (FILE *, mpz_t *, char **, size_t *);
  int filter_num_squares;
  int num_args;
  int mnpr;
  int (*filter_square1) (mpz_t s[3][3], int);
  int (*filter_square2) (mpz_t s[3][3], int);
  int (*filter_square3) (mpz_t s[3][3], int);
  int (*filter_square4) (mpz_t s[3][3], int);
  int (*filter_square5) (mpz_t s[3][3], int);
  int (*filter_square6) (mpz_t s[3][3], int);
  int (*filter_square7) (mpz_t s[3][3], int);
  int (*filter_square8) (mpz_t s[3][3], int);
};

static int
filter1 (mpz_t a[3][3], int num_squares)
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
  if (mpz_perfect_square_p (a[2][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

static int
filter2 (mpz_t a[3][3], int num_squares)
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

  if (mpz_perfect_square_p (a[0][2]))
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
filter3 (mpz_t a[3][3], int num_squares)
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
filter4 (mpz_t a[3][3], int num_squares)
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
  if (mpz_perfect_square_p (a[0][2]))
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
  if (mpz_perfect_square_p (a[2][1]))
    {
      count++;
      if (count >= num_squares)
        return 1;
    }
  return 0;
}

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

static int
search_type_12345678 (mpz_t m1, mpz_t n1, mpz_t m2, mpz_t n2, void *data, void *p)
{
  int ret = 0;
  struct per_thread_data_t *pt = (struct per_thread_data_t *)p;
  struct fv_app_morgenstern_search_mnpr_12345678_t *app = (struct fv_app_morgenstern_search_mnpr_12345678_t *) data;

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
     -  E^2  - 
     G^2  -  I^2
     -----------
     1     
     */
  //I = Z2*(Y1-X1), E = Z2*Z1, A = Z2*(Y1+X1)
  mpz_mul (pt->a[2][2], pt->z2, pt->yx1dif);
  mpz_mul (pt->a[2][2], pt->a[2][2], pt->a[2][2]);

  mpz_mul (pt->a[1][1], pt->z2, pt->z1);
  mpz_mul (pt->a[1][1], pt->a[1][1], pt->a[1][1]);

  mpz_mul (pt->a[0][0], pt->z2, pt->yx1sum);
  mpz_mul (pt->a[0][0], pt->a[0][0], pt->a[0][0]);


  //G = (Y2-X2)*Z1, E = Z2*Z1, C = (Y2+X2)*Z1.
  mpz_mul (pt->a[2][0], pt->z1, pt->yx2dif);
  mpz_mul (pt->a[2][0], pt->a[2][0], pt->a[2][0]);

  mpz_mul (pt->a[0][2], pt->z1, pt->yx2sum);
  mpz_mul (pt->a[0][2], pt->a[0][2], pt->a[0][2]);

  //B^2 = G^2 + I^2 - E^2;
  //D^2 = C^2 + I^2 - E^2;
  //F^2 = G^2 + A^2 - E^2;
  //H^2 = C^2 + A^2 - E^2;
  mpz_add (pt->a[0][1], pt->a[2][0], pt->a[2][2]);
  mpz_sub (pt->a[0][1], pt->a[0][1], pt->a[1][1]);

  mpz_add (pt->a[1][0], pt->a[0][2], pt->a[2][2]);
  mpz_sub (pt->a[1][0], pt->a[1][0], pt->a[1][1]);

  mpz_add (pt->a[1][2], pt->a[2][0], pt->a[0][0]);
  mpz_sub (pt->a[1][2], pt->a[1][2], pt->a[1][1]);

  mpz_add (pt->a[2][1], pt->a[0][2], pt->a[0][0]);
  mpz_sub (pt->a[2][1], pt->a[2][1], pt->a[1][1]);

  if (app->filter_square1 (pt->a, app->filter_num_squares))
    {
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
    }

  /*
     -----------
     -  B^2  - 
     D^2 E^2 F^2
     -  H^2  - 
     -----------
     2     
     */
  //E = Z1 * Z2;
  //H = YX1sum * Z2;
  //B = YX1dif * Z2;
  //F = YX2sum * Z1;
  //D = YX2dif * Z1;
  mpz_mul (pt->a[1][1], pt->z1, pt->z2);
  mpz_mul (pt->a[1][1], pt->a[1][1], pt->a[1][1]);
  mpz_mul (pt->a[2][1], pt->yx1sum, pt->z2);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);
  mpz_mul (pt->a[0][1], pt->yx1dif, pt->z2);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);
  mpz_mul (pt->a[1][2], pt->yx2sum, pt->z1);
  mpz_mul (pt->a[1][2], pt->a[1][2], pt->a[1][2]);
  mpz_mul (pt->a[1][0], pt->yx2dif, pt->z1);
  mpz_mul (pt->a[1][0], pt->a[1][0], pt->a[1][0]);

  //A^2 = (F^2 + H^2) / 2;
  //C^2 = (D^2 + H^2) / 2;
  //G^2 = (F^2 + B^2) / 2;
  //I^2 = (D^2 + B^2) / 2;
  mpz_add (pt->a[0][0], pt->a[1][2], pt->a[2][1]);
  mpz_cdiv_q_ui (pt->a[0][0], pt->a[0][0], 2);
  mpz_add (pt->a[0][2], pt->a[1][0], pt->a[2][1]);
  mpz_cdiv_q_ui (pt->a[0][2], pt->a[0][2], 2);
  mpz_add (pt->a[2][0], pt->a[1][2], pt->a[0][1]);
  mpz_cdiv_q_ui (pt->a[2][0], pt->a[2][0], 2);
  mpz_add (pt->a[2][2], pt->a[1][0], pt->a[0][1]);
  mpz_cdiv_q_ui (pt->a[2][2], pt->a[2][2], 2);

  if (app->filter_square2 (pt->a, app->filter_num_squares))
    {
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
    }

  /*
     -----------
     A^2 B^2  - 
     -  E^2  - 
     -  H^2 I^2
     -----------
     3     
     */
  // E = Z1 * Z2;
  // A = YX1sum * Z2;
  // I = YX1dif * Z2;
  // H = YX2sum * Z1;
  // B = YX2dif * Z1;
  mpz_mul (pt->a[1][1], pt->z1, pt->z2);
  mpz_mul (pt->a[1][1], pt->a[1][1], pt->a[1][1]);
  mpz_mul (pt->a[0][0], pt->yx1sum, pt->z2);
  mpz_mul (pt->a[0][0], pt->a[0][0], pt->a[0][0]);
  mpz_mul (pt->a[2][2], pt->yx1dif, pt->z2);
  mpz_mul (pt->a[2][2], pt->a[2][2], pt->a[2][2]);
  mpz_mul (pt->a[2][1], pt->yx2sum, pt->z1);
  mpz_mul (pt->a[2][1], pt->a[2][1], pt->a[2][1]);
  mpz_mul (pt->a[0][1], pt->yx2dif, pt->z1);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);

  // C^2 = H^2 + E^2 - A^2;
  // D^2 = H^2 + I^2 - A^2;
  // F^2 = B^2 + A^2 - I^2;
  // G^2 = B^2 + E^2 - I^2;
  mpz_add (pt->a[0][2], pt->a[2][1], pt->a[1][1]);
  mpz_sub (pt->a[0][2], pt->a[0][2], pt->a[0][0]);
  mpz_add (pt->a[1][0], pt->a[2][1], pt->a[2][2]);
  mpz_sub (pt->a[1][0], pt->a[1][0], pt->a[0][0]);
  mpz_add (pt->a[1][2], pt->a[0][1], pt->a[0][0]);
  mpz_sub (pt->a[1][2], pt->a[1][2], pt->a[2][2]);
  mpz_add (pt->a[2][0], pt->a[0][1], pt->a[1][1]);
  mpz_sub (pt->a[2][0], pt->a[2][0], pt->a[2][2]);

  if (app->filter_square3 (pt->a, app->filter_num_squares))
    {
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
    }
  /*
     -----------
     -  B^2  - 
     D^2  -  F^2
     G^2  -  I^2
     -----------
     4     
     */
  // G = Z1 * YX2dif;
  // B = YX1dif * YX2dif;
  // F = YX1sum * YX2dif;
  // I = YX1dif * Z2;
  // D = YX1dif * YX2sum;
  mpz_mul (pt->a[2][0], pt->z1, pt->yx2dif);
  mpz_mul (pt->a[2][0], pt->a[2][0], pt->a[2][0]);

  mpz_mul (pt->a[0][1], pt->yx1dif, pt->yx2dif);
  mpz_mul (pt->a[0][1], pt->a[0][1], pt->a[0][1]);

  mpz_mul (pt->a[1][2], pt->yx1sum, pt->yx2dif);
  mpz_mul (pt->a[1][2], pt->a[1][2], pt->a[1][2]);

  mpz_mul (pt->a[2][2], pt->yx1dif, pt->z2);
  mpz_mul (pt->a[2][2], pt->a[2][2], pt->a[2][2]);

  mpz_mul (pt->a[1][0], pt->yx1dif, pt->yx2sum);
  mpz_mul (pt->a[1][0], pt->a[1][0], pt->a[1][0]);

  // A^2 = F^2 + I^2 - B^2;
  // C^2 = D^2 + G^2 - B^2;
  // H^2 = D^2 + F^2 - B^2;
  // E^2 = A^2 + C^2 - H^2;
  mpz_add (pt->a[0][0], pt->a[1][2], pt->a[2][2]);
  mpz_sub (pt->a[0][0], pt->a[0][0], pt->a[0][1]);

  mpz_add (pt->a[0][2], pt->a[1][0], pt->a[2][0]);
  mpz_sub (pt->a[0][2], pt->a[0][2], pt->a[0][1]);

  mpz_add (pt->a[2][1], pt->a[1][0], pt->a[1][2]);
  mpz_sub (pt->a[2][1], pt->a[2][1], pt->a[0][1]);

  mpz_add (pt->a[1][1], pt->a[0][0], pt->a[0][2]);
  mpz_sub (pt->a[1][1], pt->a[1][1], pt->a[2][1]);

  if (app->filter_square4 (pt->a, app->filter_num_squares))
    {
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
    }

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
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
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
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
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
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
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
      ret = 1;
      if (!app->mnpr)
        app->display_square (pt->a, app->out);
      else
        return ret;
    }
  return ret;
}

int
fituvalu_morgenstern_search_mnpr_12345678 (struct fv_app_morgenstern_search_mnpr_12345678_t *app, FILE *in)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t v[4];
  for (int i = 0; i < 4; i++)
    mpz_init (v[i]);
  void *pt = per_thread_init();
  while (1)
    {
      read = app->read_record (in, v, &line, &len);
      if (read == -1)
        break;
      int disp = search_type_12345678 (v[0], v[1], v[2], v[3], app, pt);
      if (disp && app->mnpr)
        app->dump_record (v, app->out);
    }
  per_thread_destroy (pt);
  for (int i = 0; i < 4; i++)
    mpz_clear (v[i]);
  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "filter", 'f', "NUM", 0, "Only show magic squares that have at least NUM perfect squares" },
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "mnpr", 'p', 0, 0, "Show the coprime pair instead of the magic square"},
  { 0 }
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_morgenstern_search_mnpr_12345678_t *app = (struct fv_app_morgenstern_search_mnpr_12345678_t *) state->input;
  switch (key)
    {
    case 'p':
      app->mnpr = 1;
      break;
    case 'i':
      app->read_record = binary_read_four_numbers_from_stream;
      break;
    case 'f':
      app->filter_num_squares = atoi (arg);
      app->filter_square1 = filter1;
      app->filter_square2 = filter2;
      app->filter_square3 = filter3;
      app->filter_square4 = filter4;
      app->filter_square5 = filter5;
      app->filter_square6 = filter6;
      app->filter_square7 = filter7;
      app->filter_square8 = filter8;
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      app->dump_record = display_binary_four_record;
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
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Generate 3x3 magic squares with 5 perfect squares or more by creating two arithmetic progressions of three perfect squares with the center square in common.\vEither the standard input or FILE provides the parametric \"M,N P,R\" values -- four values per record to assist in the transformations.  They are pairs of coprimes.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_morgenstern_search_mnpr_12345678_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_record;
  app.filter_square1 = no_filter;
  app.filter_square2 = no_filter;
  app.filter_square3 = no_filter;
  app.filter_square4 = no_filter;
  app.filter_square5 = no_filter;
  app.filter_square6 = no_filter;
  app.filter_square7 = no_filter;
  app.filter_square8 = no_filter;
  app.out = stdout;
  app.read_record = read_four_numbers_from_stream;
  app.dump_record = display_four_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);

  return fituvalu_morgenstern_search_mnpr_12345678
    (&app, app.infile ? app.infile : stdin);
}
