/* Copyright (C) 2019, 2020 Ben Asselstine
   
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
#include <string.h>
#include <math.h>
#include <argp.h>
#include <gmp.h>
#include "magicsquareutil.h"

struct fv_app_gen_63_center_t
{
  FILE *infile;
  int in_binary;
  int out_binary;
  int num_columns;
  mpz_t *divisors;
  int num_divisors;
  mpz_t *known;
  int num_known;
  int minimum_matching_divisors;
  int check_known_multiples;
  int quicker;
};

static int
is_known_multiple (struct fv_app_gen_63_center_t *app, mpz_t *num)
{
  for (int i = 0; i < app->num_known; i++)
    {
      //precisely matching knowns go through
      if (mpz_cmp (*num, app->known[i]) <= 0)
        return 0;
      if (mpz_divisible_p (*num, app->known[i]))
        return 1;
    }
  return 0;
}

static int
prime_is_fournminusone (mpz_t i)
{
  mpz_t j, r;
  mpz_inits (j, r, NULL);
  mpz_sub_ui (j, i, 1);
  int ret = mpz_mod_ui (r, j, 4);
  mpz_clears (j, r, NULL);
  return ret == 0;
}

static void
gen_63_center (struct fv_app_gen_63_center_t *app, FILE *out)
{
  ssize_t read;
  char *line = NULL;
  char *orig_line;
  size_t len = 0;
  char *sav;
  mpz_t i, k, limit, r;
  mpz_inits (i, k, limit, r, NULL);
  int count = 0;
  while (1)
    {
      if (app->in_binary)
        {
          read = mpz_inp_raw (i, app->infile);
          if (!read)
            break;
        }
      else
        {
          read = fv_getline (&line, &len, app->infile);
          if (read == -1)
            break;
          mpz_set_str (i, line, 10);
        }
      mpz_mod_ui (r, i, 24);
      if (mpz_cmp_ui (r, 1) != 0)
        continue;
      if (mpz_divisible_ui_p (i, 3))
        continue;
      mpz_mod_ui (r, i, 10);
      if (mpz_cmp_ui (r, 3) == 0 || mpz_cmp_ui (r, 7) == 0)
        continue;
      else if (mpz_cmp_ui (r, 5) == 0)
        {
          mpz_mod_ui (r, i, 25);
          if (mpz_cmp_ui (r, 0) != 0)
            continue;
        }
      if (mpz_perfect_square_p (i))
        continue;
      mpz_sqrt (limit, i);
      count = 0;
      int next = 0;
      mpz_set (k, i);
      for (int j = 0; j < app->num_divisors; j++)
        {
          // a way to short-circuit some probably useless checks
          if (app->quicker && count <= 1 && mpz_cmp_ui (limit, j) <= 0)
            break;
          if (mpz_cmp (app->divisors[j], limit) > 0)
            break;
          if (mpz_divisible_p (k, app->divisors[j]))
            {
              if (!prime_is_fournminusone (app->divisors[j]))
                {
                  next = 1;
                  break;
                }
              mpz_div (k, k, app->divisors[j]);
              count++;
              if (count >= app->minimum_matching_divisors)
                break;
              if (mpz_cmp (k, app->divisors[j]) <= 0)
                break;
            }
        }
      if (next)
        {
          next = 0;
          continue;
        }
      //our static list ran out, let's just use probabilistic primes.
      if (mpz_cmp (app->divisors[app->num_divisors-1], limit) <= 0 &&
          count < app->minimum_matching_divisors)
        {
          mpz_t p;
          mpz_init (p);
          mpz_set (p, app->divisors[app->num_divisors-1]);
          while (mpz_cmp (p, limit) <= 0)
            {
              if (mpz_divisible_p (k, p))
                {
                  if (!prime_is_fournminusone (p))
                    {
                      next = 1;
                      break;
                    }
                  mpz_div (k, k, p);
                  count++;
                  if (count >= app->minimum_matching_divisors)
                    break;
                  if (mpz_cmp (k, p) <= 0)
                    break;
                }
              mpz_nextprime (p, p);
            }
          mpz_clear (p);
          if (next)
            {
              next = 0;
              continue;
            }
        }
      if (count < app->minimum_matching_divisors)
        continue;

      if (!is_known_multiple (app, &i) || !app->check_known_multiples)
        {
          if (app->out_binary)
            display_binary_number (&i, out);
          else
            fprintf (out, "%s", line);
        }
    }
  mpz_clears (i, k, limit, r, NULL);
  if (line)
    free (line);
  return;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_gen_63_center_t *app = (struct fv_app_gen_63_center_t *) state->input;
  char *end = NULL;
  switch (key)
    {
    case 'q':
      app->quicker = 1;
      break;
    case 'm':
        {
          long long n = strtoull (arg, &end, 10);
          if (end == NULL || *end != '\0' || n <= 0)
            argp_error (state, "invalid value `%s' for --match option", arg);
          app->minimum_matching_divisors = n;
        }
      break;
    case 'i':
      app->in_binary = 1;
      break;
    case 'o':
      app->out_binary = 1;
      break;
    case ARGP_KEY_ARG:
      app->infile = fopen (arg, "r");
      if (app->infile == NULL)
        argp_error (state, "could not open `%s' for reading", arg);
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    case ARGP_KEY_FINI:
      break;
    }
  return 0;
}

extern char *known_63_centers[];
static void
load_known_centers (struct fv_app_gen_63_center_t *app)
{
  mpz_t num;
  mpz_init (num);
  char **n = known_63_centers;
  while (*n != 0)
    {
      mpz_set_str (num, *n, 10);
      if (mpz_cmp_ui (num, 2) != 0 && mpz_cmp_ui (num, 3) != 0)
        {
          app->known =
            realloc (app->known, (app->num_known + 1) * sizeof (mpz_t));
          mpz_init_set (app->known[app->num_known], num);
          app->num_known++;
        }
      *n++;
    }
  mpz_clear (num);
}

extern char *prime_numbers[];
static void
load_primes (struct fv_app_gen_63_center_t *app)
{
  mpz_t num;
  mpz_init (num);
  char **n = prime_numbers;
  while (*n != 0)
    {
      mpz_set_str (num, *n, 10);
      if (mpz_cmp_ui (num, 2) != 0 && mpz_cmp_ui (num, 3) != 0)
        {
          app->divisors =
            realloc (app->divisors, (app->num_divisors + 1) * sizeof (mpz_t));
          mpz_init_set (app->divisors[app->num_divisors], num);
          app->num_divisors++;
        }
      *n++;
    }
  mpz_clear (num);
}

int
fituvalu_gen_63_center (struct fv_app_gen_63_center_t *app, FILE *out)
{
  load_primes (app);
  load_known_centers (app);
  gen_63_center (app, out);
  return 0;
}

static struct argp_option
options[] =
{
  { "match", 'm', "NUM", 0, "Candidate must have NUM divisors (Default 3)"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "quicker", 'q', 0, OPTION_HIDDEN, "Short-circuit a bunch of prime division checks"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Generate center cells suitable for magic squares of type 6:3.  Odd numbers are passed in on the standard input or FILE and the suitable ones are shown.\vIncoming numbers are generated with `seq 1 2 10000`, etc.  The `search-63' program is suitable for passing this program's output to.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_gen_63_center_t app;
  memset (&app, 0, sizeof (app));
  app.infile = stdin;
  app.minimum_matching_divisors = 3;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_gen_63_center (&app, stdout);
}

