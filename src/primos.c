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
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <argp.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <gmp.h>
#include <pthread.h>
#include "magicsquareutil.h"


struct fv_app_morgenstern_search_mnpr_12345678_t;
static int
no_filter (mpz_t a[3][3], int num)
{
  return 1;
}

struct fv_app_morgenstern_search_mnpr_12345678_t
{
  FILE *out;
  FILE *infile;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  void (*dump_record) (mpz_t *, FILE *out);
  int (*read_record) (FILE *, mpz_t *, char **, size_t *);
  int filter_num_squares;
  int num_args;
  int (*filter_square1) (mpz_t s[3][3], int);
  int (*filter_square2) (mpz_t s[3][3], int);
  int (*filter_square3) (mpz_t s[3][3], int);
  int (*filter_square4) (mpz_t s[3][3], int);
  int (*filter_square5) (mpz_t s[3][3], int);
  int (*filter_square6) (mpz_t s[3][3], int);
  int (*filter_square7) (mpz_t s[3][3], int);
  int (*filter_square8) (mpz_t s[3][3], int);
  mpz_t prime_one;
  mpz_t prime_two;
};

static int
search_type_12345678 (mpz_t m1, mpz_t n1, mpz_t m2, mpz_t n2, void *data, void *p)
{
  int ret = 0;
  struct morgenstern_per_thread_data_t *pt = (struct morgenstern_per_thread_data_t *)p;
  struct fv_app_morgenstern_search_mnpr_12345678_t *app = (struct fv_app_morgenstern_search_mnpr_12345678_t *) data;
  morgenstern_precalc (m1, n1, m2, n2, pt);

  morgenstern_type_1_calc_step_1 (pt);
    {
      morgenstern_type_1_calc_step_2 (pt);
      if (app->filter_square1 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_2_calc_step_1 (pt);
    {
      morgenstern_type_2_calc_step_2 (pt);
      if (app->filter_square2 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_3_calc_step_1 (pt);
    {
      morgenstern_type_3_calc_step_2 (pt);
      if (app->filter_square3 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_4_calc_step_1 (pt);
    {
      morgenstern_type_4_calc_step_2 (pt);
      if (app->filter_square4 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_5_calc_step_1 (pt);
    {
      morgenstern_type_5_calc_step_2 (pt);
      if (app->filter_square5 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_6_calc_step_1 (pt);
    {
      morgenstern_type_6_calc_step_2 (pt);
      if (app->filter_square6 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_7_calc_step_1 (pt);
    {
      morgenstern_type_7_calc_step_2 (pt);
      if (app->filter_square7 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }

  morgenstern_type_8_calc_step_1 (pt);
    {
      morgenstern_type_8_calc_step_2 (pt);
      if (app->filter_square8 (pt->a, app->filter_num_squares))
        {
          ret = 1;
          app->display_square (pt->a, app->out);
        }
    }
  return ret;
}

int
fituvalu_morgenstern_search_mnpr_12345678 (struct fv_app_morgenstern_search_mnpr_12345678_t *app, FILE *in)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t v[10];
  for (int i = 0; i < 10; i++)
    mpz_init (v[i]);
  void *pt = morgenstern_per_thread_init();
  while (1)
    {
      read = read_tabbed_numbers_from_stream (in, v, 10, &line, &len);
      if (read == -1)
        break;
      for (int i = 0; i < 5; i++)
        for (int j = 0; j < 10; j++)
          {
            if (i == j)
              continue;
            search_type_12345678 (app->prime_one, v[i], app->prime_two, v[j],
                                  app, pt);
            search_type_12345678 (app->prime_one, v[j], app->prime_two, v[i],
                                  app, pt);
            search_type_12345678 (v[i], app->prime_one, v[j], app->prime_two,
                                  app, pt);
            search_type_12345678 (v[j], app->prime_two, v[j], app->prime_one,
                                  app, pt);
          }
      //search_type_12345678 (v[0], v[1], v[2], v[3], app, pt);
    }
  morgenstern_per_thread_destroy (pt);
  for (int i = 0; i < 10; i++)
    mpz_clear (v[i]);
  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "filter", 'f', "NUM", 0, "Only show magic squares that have at least NUM perfect squares" },
  { "first", '1', "NUM", 0, "Set the first prime (Default 3)"},
  { "second", '2', "NUM", 0, "Set the second prime (Default 3)"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { 0 }
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_morgenstern_search_mnpr_12345678_t *app = (struct fv_app_morgenstern_search_mnpr_12345678_t *) state->input;
  switch (key)
    {
    case 'f':
      app->filter_num_squares = atoi (arg);
      app->filter_square1 = morgenstern_type_1_filter;
      app->filter_square2 = morgenstern_type_2_filter;
      app->filter_square3 = morgenstern_type_3_filter;
      app->filter_square4 = morgenstern_type_4_filter;
      app->filter_square5 = morgenstern_type_5_filter;
      app->filter_square6 = morgenstern_type_6_filter;
      app->filter_square7 = morgenstern_type_7_filter;
      app->filter_square8 = morgenstern_type_8_filter;
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      app->dump_record = display_binary_four_record;
      break;
    case '1':
      mpz_set_str (app->prime_one, arg, 10);
      break;
    case '2':
      mpz_set_str (app->prime_two, arg, 10);
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 1)
        argp_error (state, "too many arguments");
      else
        {
          if (access (arg, R_OK) == 0)
            {
              app->infile = fopen (arg, "r");
              app->num_args++;
            }
        }
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      mpz_inits (app->prime_one, app->prime_two, NULL);
      mpz_set_ui (app->prime_one, 3);
      mpz_set_ui (app->prime_two, 7);
      break;
    }
  return 0;
}

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Generate 3x3 magic squares with 5 perfect squares or more by suppylying a FILE containing primes from primos.mat.br.  The program works by generating M,N,P,R sequences using 3, 7 and two of the primes on every row.\vFILE contains 10 primes per line separated by TABs.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_morgenstern_search_mnpr_12345678_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_record;
  app.filter_square1 = no_filter;
  app.filter_square2 = no_filter;
  app.filter_square3 = no_filter;
  app.filter_square4 = no_filter;
  app.filter_square5 = no_filter;
  app.filter_square6 = no_filter;
  app.filter_square7 = no_filter;
  app.filter_square8 = no_filter;
  app.out = stdout;
  app.read_record = read_four_numbers_from_stream;
  app.dump_record = display_four_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);

  return fituvalu_morgenstern_search_mnpr_12345678
    (&app, app.infile ? app.infile : stdin);
}
