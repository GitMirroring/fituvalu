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
#include "magicsquareutil.h"

struct fv_app_coprime_pair_t
{
  void (*display_pair) (mpz_t *o, mpz_t *t, FILE *out);
  int (*read_pair) (FILE *, mpz_t *, char **, size_t *);
};

int
coprime (mpz_t *progression)
{
  //progression must already be sorted
  mpz_t gcd;
  mpz_init (gcd);
  mpz_gcd (gcd, progression[0], progression[1]);
  int ret = mpz_cmp_ui (gcd, 1);
  mpz_clear (gcd);
  return ret == 0;
}

int
fituvalu_coprime_pair (struct fv_app_coprime_pair_t *app, FILE *in, FILE *out)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t a[2];

  for (int i = 0; i < 2; i++)
    mpz_init (a[i]);

  while (1)
    {
      read = app->read_pair (in, a, &line, &len);
      if (read == -1)
        break;
      if (coprime (a))
        app->display_pair (&a[0], &a[1], out);
    }

  for (int i = 0; i < 2; i++)
    mpz_clear (a[i]);

  if (line)
    free (line);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_coprime_pair_t *app = (struct fv_app_coprime_pair_t *) state->input;
  switch (key)
    {
    case 'i':
      app->read_pair = binary_read_two_numbers_from_stream;
      break;
    case 'o':
      app->display_pair = display_binary_two_record;
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, 0,
  "Accept pairs of numbers from the standard input, and if they are coprimes display them.\vThe two values must be separated by a comma and terminated by a newline.  A coprime is when the greatest common divisor between two numbers is 1.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_coprime_pair_t app;
  memset (&app, 0, sizeof (app));
  app.display_pair = display_two_record;
  app.read_pair = read_two_numbers_from_stream;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_coprime_pair (&app, stdin, stdout);
}
