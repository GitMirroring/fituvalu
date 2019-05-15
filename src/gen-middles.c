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
#include <gmp.h>
#include <argp.h>
#include <string.h>
#include <stdlib.h>
#include "magicsquareutil.h"

struct fv_app_gen_middles_t
{
  mpz_t stop;
  void (*dump_func) (mpz_t *, FILE *);
};

static void
dump_binary_num (mpz_t *i, FILE *out)
{
  mpz_out_raw (out, *i);
}

static void
dump_num (mpz_t *i, FILE *out)
{
  char *buf = malloc (mpz_sizeinbase (*i, 10) + 2);
  mpz_get_str (buf, 10, *i);
  fprintf (out, "%s", buf);
  fprintf (out, "\n");
  free (buf);
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_gen_middles_t *app = (struct fv_app_gen_middles_t *) state->input;
  switch (key)
    {
    case 's':
      mpz_set_str (app->stop, arg, 10);
      break;
    case 'o':
      app->dump_func = dump_binary_num;
      break;
    case ARGP_KEY_ARG:
      argp_error (state, "too many arguments");
      break;
    case ARGP_KEY_INIT:
      app->dump_func = dump_num;
      mpz_init (app->stop);
      break;
    }
  return 0;
}

static int
has_a_pair (mpz_t sum)
{
  int found = 0;
  mpz_t i, iroot, diff, limit;
  mpz_inits (i, iroot, diff, limit, NULL);
  mpz_cdiv_q_ui (limit, sum, 2);
  mpz_set_ui (i, 1);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, sum, i);
      if (mpz_perfect_square_p (diff))
        {
          found = 1;
          break;
        }
      if (mpz_cmp_ui (i, 1) == 0)
        {
          mpz_set_ui (i, 4);
          mpz_set_ui (iroot, 2);
          continue;
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, diff, limit, NULL);
  return found;
}

static void
generate_progression (mpz_t *progression, mpz_t mtwo, mpz_t ntwo)
{
  mpz_t mn, twomn, m, n;
  mpz_inits (mn, twomn, m, n, NULL);
  mpz_sqrt (m, mtwo);
  mpz_sqrt (n, ntwo);
  mpz_mul (mn, m, n);
  mpz_mul_ui (twomn, mn, 2);
  mpz_sub (progression[0], progression[1], twomn);
  mpz_add (progression[2], progression[1], twomn);
  mpz_clears (mn, twomn, m, n, NULL);
}

static int
has_gcd_one (mpz_t num)
{
  int found = 0;
  mpz_t i, iroot, diff, limit;
  mpz_inits (i, iroot, diff, limit, NULL);
  mpz_cdiv_q_ui (limit, num, 2);
  mpz_set_ui (i, 1);
  while (1)
    {
      if (mpz_cmp (i, limit) > 0)
        break;

      mpz_sub (diff, num, i);
      if (mpz_perfect_square_p (diff))
        {
          //okay make the progression and check gcd is 1
          mpz_t p[3], gcd;
          mpz_inits (p[0], p[1], p[2], gcd, NULL);
          mpz_set (p[1], num);
          generate_progression (p, i, diff);
          mpz_gcd (gcd, p[0], p[1]);
          mpz_gcd (gcd, gcd, p[2]);
          found = mpz_cmp_ui (gcd, 1) == 0;
          mpz_clears (p[0], p[1], p[2], gcd, NULL);
          if (found)
            break;
        }
      if (mpz_cmp_ui (i, 1) == 0)
        {
          mpz_set_ui (i, 4);
          mpz_set_ui (iroot, 2);
          continue;
        }
      mpz_add (i, i, iroot);
      mpz_add (i, i, iroot);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (iroot, iroot, 1);
    }
  mpz_clears (i, iroot, diff, limit, NULL);
  return found;
}

static int
middle_seq (struct fv_app_gen_middles_t *app, FILE *out)
{
  int incr;
  int flipflop = 1;
  mpz_t i, root;
  mpz_inits (i, root, NULL);
  mpz_set_ui (i, 25);
  mpz_sqrt (root, i);
  if (mpz_cmp_ui (root, 0) == 0)
    mpz_add_ui (root, root, 1);
  mpz_mul (i, root, root);

  app->dump_func (&i, out);

  while (1)
    {
      if (flipflop)
        incr = 8;
      else
        incr = 4;
      flipflop = !flipflop;
      for (int j = 0; j < incr; j++)
        {
          mpz_add (i, i, root);
          mpz_add (i, i, root);
          mpz_add_ui (i, i, 1);
          mpz_add_ui (root, root, 1);
        }
      if (mpz_cmp_ui (app->stop, 0) > 0 && mpz_cmp (i, app->stop) > 0)
        break;
      if (has_a_pair (i))
        {
          if (has_gcd_one (i))
            app->dump_func (&i, out);
        }
    }
  mpz_clears (i, root, NULL);
  return 0;
}

int
fituvalu_gen_middles (struct fv_app_gen_middles_t *app, FILE *in, FILE *out)
{
  return middle_seq (app, out);
}

static struct argp_option
options[] =
{
  { "stop", 's', "NUM", 0, "Stop when we exceed NUM"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "",
  "Compute a sequence of middle square for a three square progression.\vThis pattern emerged in the middles of the three square progressions that form 3x3 magic squares with 6 perfect squares.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_gen_middles_t app;
  memset (&app, 0, sizeof (app));
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_gen_middles (&app, stdin, stdout);

}
