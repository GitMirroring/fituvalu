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
#include <argz.h>
#include "magicsquareutil.h"

struct fv_app_count_unique_factors_t
{
  int limit;
  FILE *out;
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_count_unique_factors_t *app = (struct fv_app_count_unique_factors_t *) state->input;
  switch (key)
    {
    case 'l':
      app->limit = atoi (arg);
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

static int
count_factors (struct fv_app_count_unique_factors_t *app, char *argz, size_t len)
{
  mpz_t num, prev_num;
  mpz_inits (num, prev_num, NULL);
  char *l = NULL;
  l = argz_next (argz, len, l);


  int count = 0;

  while ((l = argz_next (argz, len, l)))
    {
      mpz_set_str (num, l, 10);
      if (mpz_cmp (num, prev_num) != 0)
        {
          count++;
          if (count >= app->limit)
            break;
        }
      mpz_set (prev_num, num);
    }

  mpz_clears(num, prev_num, NULL);
  return count;
}

int
fituvalu_count_unique_factors (struct fv_app_count_unique_factors_t *app, FILE *in)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;

  mpz_t n;
  mpz_init (n);
  while (1)
    {
      read = fv_getline (&line, &len, in);
      if (read == -1)
        break;
      char *argz = NULL;
      size_t argz_len = 0;
      argz_create_sep (line, ' ', &argz, &argz_len);
      mpz_set_str (n, argz, 10);

      int count = count_factors (app, argz, argz_len);
      if (count >= app->limit)
        display_textual_number (&n, app->out);
      free (argz);
    }
  mpz_clear (n);

  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "limit", 'l', "NUM", 0, "Show numbers with at least NUM unique factors"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, 0,
  "Accept input from GNU factor, and display numbers that are composed of 3 or more factors.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_count_unique_factors_t app;
  memset (&app, 0, sizeof (app));
  app.out = stdout;
  app.limit = 3;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_count_unique_factors (&app, stdin);
}
