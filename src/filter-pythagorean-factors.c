/* Copyright (C) 2020 Ben Asselstine
   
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

struct fv_app_filter_pythag_factor_t
{
  FILE *out;
  void (*dump_func) (mpz_t *, FILE *);
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_filter_pythag_factor_t *app = (struct fv_app_filter_pythag_factor_t *) state->input;
  switch (key)
    {
    case 'o':
      app->dump_func = display_binary_number;
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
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

int
fituvalu_filter_pythag_factor (struct fv_app_filter_pythag_factor_t *app, FILE *in)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;

  mpz_t m, n;
  mpz_inits (m, n, NULL);
  while (1)
    {
      read = fv_getdelim (&line, &len, ':', in);
      if (read == -1)
        break;
      else
        {
          char *colon = strchr (line, ':');
          if (colon)
            *colon = '\0';
          else
            break;
          if (mpz_set_str (n, line, 10) < 0)
            break;
          read = fv_getline (&line, &len, in);

          if (read == -1)
            break;
          else
            {
              char *p = strdup (&line[1]);
              char *sav = NULL;
              int all_pythagorean_primes = 1;
              for (char *l = strtok_r (p, " \n", &sav); l;
                   l = strtok_r (NULL, " \n", &sav))
                {
                  mpz_set_str (m, l, 10);
                  if (!prime_is_fournminusone (m))
                    {
                      all_pythagorean_primes = 0;
                      break;
                    }
                }
              free (p);
              if (all_pythagorean_primes)
                app->dump_func (&n, app->out);
            }

        }
    }
  mpz_clears (m, n, NULL);

  if (line)
    free (line);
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
  options, parse_opt, 0,
  "Accept input from GNU factor on the standard input and display numbers that have factors consisting only of pythagorean primes.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_filter_pythag_factor_t app;
  memset (&app, 0, sizeof (app));
  app.out = stdout;
  app.dump_func = display_textual_number;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_filter_pythag_factor (&app, stdin);
}
