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

struct fv_app_check_prime_t
{
  int invert;
  int maybe;
  FILE *out;
  void (*dump_func) (mpz_t *, FILE *);
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_check_prime_t *app = (struct fv_app_check_prime_t *) state->input;
  switch (key)
    {
    case 'o':
      app->dump_func = display_binary_number;
      break;
    case 'v':
      app->invert = 1;
      break;
    case 'm':
      app->maybe = 1;
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

int
fituvalu_check_prime (struct fv_app_check_prime_t *app, FILE *in)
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
      mpz_set_str (n, line, 10);
      int is_prime = 0;

      //15 is the lowest number that the GMP manual recommends
      if (app->maybe)
        is_prime = mpz_probab_prime_p (n, 15);
      else
        is_prime = mpz_probab_prime_p (n, 50);
      if ((is_prime && !app->invert) ||
          !is_prime && app->invert)
        app->dump_func (&n, app->out);
    }
  mpz_clear (n);

  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "invert", 'v', 0, 0, "Show numbers that aren't prime"},
  { "maybe", 'm', 0, 0, "Use a quick method for probable primes"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, 0,
  "Accept a number and display it if it's prime.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_check_prime_t app;
  memset (&app, 0, sizeof (app));
  app.out = stdout;
  app.dump_func = display_textual_number;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_check_prime (&app, stdin);
}
