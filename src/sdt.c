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
#include <stdio.h>
#include <gmp.h>
#include <argp.h>
#include <string.h>
#include <stdlib.h>
#include "magicsquareutil.h"


struct fv_app_sdt_t
{
  FILE *infile;
  int num_args;
  mpz_t num;
  int (*read_tuple) (FILE *, mpz_t *, char **, size_t *);
  void (*display_tuple) (mpz_t s[3], FILE *out);
};

static void
show_square_diff_row (struct fv_app_sdt_t *app, mpz_t *row, mpz_t *i, mpz_t icount, FILE *out)
{
  mpz_t jcount, j, col, a[3];
  mpz_inits (jcount, j, col, NULL);
  mpz_inits (a[0], a[1], a[2], NULL);
  mpz_set_ui (jcount, 3);
  mpz_set (j, *i);
  mpz_set_ui (col, 1);
  mpz_add_ui (*row, *row, 1);
  while (1)
    {
      mpz_set (a[0], j);
      mpz_set (a[1], *row);
      mpz_set (a[2], col);
      app->display_tuple (a, out);
      mpz_sub (j, j, jcount);
      if (mpz_cmp (j, icount) < 0)
        break;
      mpz_add_ui (jcount, jcount, 2);
      mpz_add_ui (col, col, 1);
    }
  mpz_clears (a[0], a[1], a[2], NULL);
  mpz_clears (jcount, j, col, NULL);
}

int
show_square_diff_triangle (struct fv_app_sdt_t *app, mpz_t *num, FILE *out)
{
  mpz_t finish, i, j, icount, jcount, row, col, a[3];
  mpz_inits (finish, i, j, icount, jcount, row, col, NULL);
  mpz_inits (a[0], a[1], a[2], NULL);
  mpz_set (finish, *num);
  mpz_set_ui (icount, 3);
  mpz_set (i, icount);
  mpz_set_ui (row, 2);
  while (1)
    {
      mpz_set_ui (jcount, 3);
      mpz_set (j, i);
      mpz_set_ui (col, 1);
      while (1)
        {
          mpz_set (a[0], j);
          mpz_set (a[1], row);
          mpz_set (a[2], col);
          app->display_tuple (a, out);
          mpz_sub (j, j, jcount);
          if (mpz_cmp (j, icount) < 0)
            break;
          mpz_add_ui (jcount, jcount, 2);
          mpz_add_ui (col, col, 1);
        }
      mpz_add (j, j, jcount);
      if (mpz_cmp (j, finish) >= 0)
        break;
      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  mpz_clears (a[0], a[1], a[2], NULL);
  mpz_clears (finish, i, j, icount, jcount, row, col, NULL);
  return 0;
}

int
fituvalu_square_diff_triangle (struct fv_app_sdt_t *app, mpz_t *num, FILE *out)
{
  if (app->infile)
    {
      char *line = NULL;
      size_t len = 0;
      ssize_t read;
      mpz_t a[3];

      for (int i = 0; i < 3; i++)
        mpz_init (a[i]);

      while (1)
        {
          read = app->read_tuple (app->infile, a, &line, &len);
          if (read == -1)
            break;
          show_square_diff_row (app, &a[0], &a[1], a[2], out);
        }

      for (int i = 0; i < 3; i++)
        mpz_clear (a[i]);

      if (line)
        free (line);
      return 0;
    }
  else
    return show_square_diff_triangle (app, &app->num, out);
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_sdt_t *app = (struct fv_app_sdt_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_tuple = display_binary_three_record;
      break;
    case 'i':
      app->read_tuple = binary_read_three_numbers_from_stream;
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 1)
        argp_error (state, "too many arguments");
      else
        {
          mpz_init_set_str (app->num, arg, 10);
          app->num_args++;
        }
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[MAX-DIST]",
  "Find differences of every two squares up to MAX-DIST.  This program generates records of the form: difference, square 1, square 2.\vWhen MAX-DIST is not provided, the following records are accepted on the standard input: the row number of the triangle, the value of that number, and the value to stop the column at.  The `seq-sdt' program generates these records.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_sdt_t app;
  memset (&app, 0, sizeof (app));
  app.display_tuple = display_three_record;
  app.read_tuple = read_three_numbers_from_stream;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  if (!app.num_args)
    app.infile = stdin;
  fituvalu_square_diff_triangle (&app, &app.num, stdout);
  return 0;
}
