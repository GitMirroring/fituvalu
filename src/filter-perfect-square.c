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
};
static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_perfect_square_t *app = (struct fv_app_perfect_square_t *) state->input;
  int type, square;
  switch (key)
    {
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
fituvalu_perfect_square (struct fv_app_perfect_square_t *app,  FILE *in, FILE *out)
{
  ssize_t nread;
  char *line = NULL;
  size_t len = 0;
  mpz_t num;
  mpz_init (num);
  while ((nread = getline(&line, &len, in)) != -1)
    {
      mpz_set_str (num, line, 10);
      if (app->invert && mpz_perfect_square_p (num) == 0)
        fprintf (out, "%s", line);
      else if (!app->invert && mpz_perfect_square_p (num))
        fprintf (out, "%s", line);
    }

  mpz_clear (num);
  free(line);
  return 0;
}

static struct argp_option
options[] =
{
  { "invert", 'v', 0, 0, "Show the numbers that aren't perfect squares"},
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
  return fituvalu_perfect_square (&app, stdin, stdout);
}
