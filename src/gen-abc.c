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

struct fv_app_generate_abc_t
{
  mpz_t max;
  void (*display_numbers) (mpz_t *s, int, FILE *out);
};

int
fituvalu_generate_abc (struct fv_app_generate_abc_t *app, FILE *in, FILE *out)
{
  mpz_t a[3];
  mpz_inits (a[0], a[1], a[2], NULL);
  for (mpz_set_ui (a[0], 2); mpz_cmp (a[0], app->max) < 0; mpz_add_ui (a[0], a[0], 2))
    {
      for (mpz_set_ui (a[1], 2); mpz_cmp (a[1], app->max) < 0; mpz_add_ui (a[1], a[1], 2))
        {
          if (mpz_cmp (a[0], a[1]) == 0)
            continue;
          for (mpz_set_ui (a[2], 1); mpz_cmp (a[2], app->max) < 0; mpz_add_ui (a[2], a[2], 2))
            {
              if (mpz_cmp (a[2], a[1]) == 0)
                continue;
              if (mpz_cmp (a[2], a[0]) == 0)
                continue;
              app->display_numbers (a, 3, out);
            }
        }
    }
  mpz_clears (a[0], a[1], a[2], NULL);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_generate_abc_t *app = (struct fv_app_generate_abc_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_numbers = disp_binary_record;
      break;
    case ARGP_NO_ARGS:
      argp_error (state, "not enough arguments");
      break;
    case ARGP_KEY_ARG:
      mpz_set_str (app->max, arg, 10);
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
  options, parse_opt, "MAX",
  "Generate a sequence of numbers suitable for the `lucas-square' program.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_generate_abc_t app;
  memset (&app, 0, sizeof (app));
  app.display_numbers = disp_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_generate_abc (&app, stdin, stdout);
}
