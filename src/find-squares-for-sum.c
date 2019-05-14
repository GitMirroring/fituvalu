/* Copyright (C) 2017 Ben Asselstine
   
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
#include <stdlib.h>
#include <math.h>
#include <argp.h>
#include <string.h>
#include <gmp.h>
#include <stdbool.h>
#include "magicsquareutil.h"

struct fv_app_find_squares_for_sum_t
{
  mpz_t sum;
  void (*display_numbers) (mpz_t *s, int, FILE *out);
};

int
fituvalu_find_squares_for_sum (struct fv_app_find_squares_for_sum_t *app, FILE *out)
{
  int found = 0;
  mpz_t i, iroot, diff, limit;
  mpz_inits (i, iroot, diff, limit, NULL);
  mpz_cdiv_q_ui (limit, app->sum, 2);
  mpz_set_ui (i, 1);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, app->sum, i);
      if (mpz_perfect_square_p (diff))
        {
          mpz_t v[2];
          mpz_init_set (v[0], i);
          mpz_init_set (v[1], diff);
          app->display_numbers (v, 2, out);
          mpz_clears (v[0], v[1], NULL);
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
  mpz_clears (i, iroot, diff, limit, NULL);
  return found;
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_find_squares_for_sum_t *app = (struct fv_app_find_squares_for_sum_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_numbers = disp_binary_record;
      break;
    case ARGP_NO_ARGS:
      argp_error (state, "not enough arguments");
      break;
    case ARGP_KEY_ARG:
      mpz_set_str (app->sum, arg, 10);
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "SUM",
  "List the pairs of squares that add up to SUM.\vThe middle element of every three square progression is the sum of two squares.  This program gives you the prospective pairs.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_find_squares_for_sum_t app;
  memset (&app, 0, sizeof (app));
  app.display_numbers = disp_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_find_squares_for_sum (&app, stdout);
}
