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
#include <gmp.h>
#include <argp.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include "magicsquareutil.h"


struct fv_app_seq_sdt_t
{
  void (*display_tuple) (mpz_t s[3], FILE *out);
  FILE *infile;
  int num_args;
  mpz_t min;
  mpz_t max;
};

int
fituvalu_seq_sdt (struct fv_app_seq_sdt_t *app, mpz_t *min, mpz_t *max, FILE *out)
{
  mpz_t root, rootplustwo, i, j, icount, jcount, row, a[3];
  mpz_inits (root, rootplustwo, i, j, icount, jcount, row, NULL);
  mpz_inits (a[0], a[1], a[2], NULL);
  if (mpz_cmp_ui (*min, 0) == 0)
    mpz_set_ui (root, 1);
  else
    mpz_set (root, *min);
  mpz_set (rootplustwo, root);
  mpz_add_ui (rootplustwo, rootplustwo, 2);
  mpz_mul (i, root, rootplustwo);

  mpz_set_ui (jcount, 0);
  mpz_add (jcount, root, root);
  mpz_add_ui (jcount, jcount, 1);

  mpz_sub_ui (rootplustwo, rootplustwo, 1);
  mpz_sub_ui (root, root, 1);
  mpz_mul (j, root, rootplustwo);

  mpz_sub (icount, i, j);

  for (mpz_add_ui (row, root, 1); mpz_cmp (row, *max) < 0; mpz_add_ui (row, row, 1))
    {
      mpz_set (a[0], row);
      mpz_set (a[1], i);
      mpz_set (a[2], icount);
      app->display_tuple (a, out);
      mpz_add_ui (icount, icount, 2);
      mpz_add_ui (jcount, jcount, 2);
      mpz_add (i, i, jcount);
    }
  mpz_clears (root, rootplustwo, i, j, icount, jcount, row, NULL);
  mpz_clears (a[0], a[1], a[2], NULL);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_seq_sdt_t *app = (struct fv_app_seq_sdt_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_tuple = display_binary_three_record;
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 2)
        argp_error (state, "too many arguments");
      else if (app->num_args == 0)
        {
          mpz_set_str (app->max, arg, 10);
          app->num_args++;
        }
      else
        {
          mpz_set (app->min, app->max);
          mpz_set_str (app->max, arg, 10);
          app->num_args++;
        }
      break;
    case ARGP_KEY_INIT:
      mpz_inits (app->min, app->max, NULL);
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
  options, parse_opt, "MAX\nMIN MAX",
  "Generate records that form the spine of a square diff triangle.\vMIN and MAX refer to row numbers.  The `sdt' program accepts the records that this program generates, from which it can then generate the columns.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_seq_sdt_t app;
  memset (&app, 0, sizeof (app));
  app.display_tuple = display_three_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  fituvalu_seq_sdt (&app, &app.min, &app.max, stdout);
  return 0;
}
