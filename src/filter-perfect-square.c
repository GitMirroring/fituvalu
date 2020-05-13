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
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <argp.h>
#include <gmp.h>
#include <string.h>
#include "magicsquareutil.h"
struct fv_app_perfect_square_t
{
  int invert;
  int num_filters;
  mpz_t *filter;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int (*read_square) (FILE *, mpz_t (*)[3][3], char **, size_t *);
  int (*read_number) (FILE *, mpz_t *, char **, size_t *);
  void (*write_number) (mpz_t *i, FILE *out);
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_perfect_square_t *app = (struct fv_app_perfect_square_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_square = display_binary_square_record;
      app->write_number = display_binary_number;
      break;
    case 'i':
      app->read_number = binary_read_one_number_from_stream;
      app->read_square = binary_read_square_from_stream;
      break;
    case 'f':
        {
          mpz_t n;
          mpz_init (n);
          if (mpz_set_str (n, arg, 10) == 0)
            {
              if (mpz_perfect_square_p (n))
                {
                  app->filter =
                    realloc (app->filter,
                             sizeof (mpz_t) * (app->num_filters + 1));
                  mpz_init_set (app->filter[app->num_filters], n);
                  app->num_filters++;
                }
              else
                argp_error (state, "invalid argument to --filter");
            }
          else
            argp_error (state, "invalid argument to --filter");
          mpz_clear (n);
        }
      break;
    case 'v':
      app->invert = !app->invert;
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

int
fituvalu_filter_perfect_square (struct fv_app_perfect_square_t *app,  FILE *in, FILE *out)
{
  int i, j, k;
  char *line = NULL;
  size_t len = 0;
  mpz_t a[3][3];
  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_init (a[i][j]);

  while (1)
    {
      ssize_t read = app->read_square (in, &a, &line, &len);
      if (read == -1)
        return 0;
      int found = 0;
      for (int k = 0; k < app->num_filters; k++)
        {
          for (i = 0; i < 3; i++)
            {
              for (j = 0; j < 3; j++)
                if (mpz_cmp (a[i][j], app->filter[k]) == 0)
                  {
                    found++;
                    break;
                  }
            }
        }
      if (found == app->num_filters)
        app->display_square (a, out);
    }

  for (i = 0; i < 3; i++)
    for (j = 0; j < 3; j++)
      mpz_clear (a[i][j]);
      
  free (line);
  return 0;
}

int
fituvalu_perfect_square (struct fv_app_perfect_square_t *app,  FILE *in, FILE *out)
{
  mpz_t num;
  mpz_init (num);
  char *line = NULL;
  size_t len = 0;
  ssize_t read;

  while (1)
    {
      read = app->read_number (in, &num, &line, &len);
      if (read == -1)
        break;
      if (app->invert && mpz_perfect_square_p (num) == 0)
        app->write_number (&num, out);
      else if (!app->invert && mpz_perfect_square_p (num))
        app->write_number (&num, out);
    }

  if (line)
    free (line);
  mpz_clear (num);
  return 0;
}

static struct argp_option
options[] =
{
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "invert", 'v', 0, 0, "Show the numbers that aren't perfect squares"},
  { "filter", 'f', "NUM", 0, "Accept 3x3 magic squares and only show ones containing NUM"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, 0,
  "Accept numbers from the standard input and display them if they're a perfect square.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_perfect_square_t app;
  memset (&app, 0, sizeof (app));
  argp_parse (&argp, argc, argv, 0, 0, &app);
  app.display_square = display_square_record;
  app.read_square = read_square_from_stream;
  app.write_number = display_textual_number;
  app.read_number = read_one_number_from_stream;
  if (app.filter)
    return fituvalu_filter_perfect_square (&app, stdin, stdout);
  else
    return fituvalu_perfect_square (&app, stdin, stdout);
}
