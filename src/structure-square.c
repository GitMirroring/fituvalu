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

struct fv_app_find_structure_type_t
{
  int twobytwo;
  int (*read_square) (FILE *, mpz_t (*)[3][3], char **, size_t *);
  void (*display_square) (mpz_t s[3][3], FILE *out);
  char *filter;
};

static void
show_twobytwo (struct fv_app_find_structure_type_t *app, mpz_t s[3][3], FILE *out)
{
  mpz_t sum;
  mpz_init (sum);
  mpz_add (sum, s[0][0], s[0][1]);
  mpz_add (sum, sum, s[1][0]);
  mpz_add (sum, sum, s[1][1]);
  display_textual_number_no_newline (sum, out);
  fprintf (out, ", ");
  mpz_add (sum, s[0][1], s[0][2]);
  mpz_add (sum, sum, s[1][1]);
  mpz_add (sum, sum, s[1][2]);
  display_textual_number_no_newline (sum, out);
  fprintf (out, ", ");
  mpz_add (sum, s[1][0], s[1][1]);
  mpz_add (sum, sum, s[2][0]);
  mpz_add (sum, sum, s[2][1]);
  display_textual_number_no_newline (sum, out);
  fprintf (out, ", ");
  mpz_add (sum, s[1][1], s[1][2]);
  mpz_add (sum, sum, s[2][1]);
  mpz_add (sum, sum, s[2][2]);
  display_textual_number_no_newline (sum, out);
  fprintf (out, ",\n");
  mpz_clear (sum);
}

static void
show_structure_type (struct fv_app_find_structure_type_t *app, mpz_t s[3][3], FILE *out)
{
  mpz_t n[3];
  mpz_inits (n[0], n[1], n[2], NULL);

  mpz_set (n[0], s[1][1]);

  mpz_sub (n[1], s[0][0], s[1][1]);
  mpz_abs (n[1], n[1]);

  mpz_sub (n[2], s[2][1], s[0][0]);
  mpz_abs (n[2], n[2]);

  display_three_record (n, out);
  mpz_clears (n[0], n[1], n[2], NULL);
}

int
fituvalu_find_structure_type (struct fv_app_find_structure_type_t *app, FILE *in, FILE *out)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;

  is_magic_square_init ();
  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);
  while (1)
    {
      read = app->read_square (in, &s, &line, &len);
      if (read == -1)
        break;
      if (is_magic_square (s, 1))
        {
          if (app->filter)
            ;
          else if (app->twobytwo)
            show_twobytwo (app, s, out);
          else
            show_structure_type (app, s, out);
        }
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);

  if (line)
    free (line);
  is_magic_square_fini ();
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_find_structure_type_t *app = (struct fv_app_find_structure_type_t *) state->input;
  switch (key)
    {
    case 'o':
      app->display_square = display_binary_square_record;
      break;
    case 'f':
      app->filter = arg;
      break;
    case 'i':
      app->read_square = binary_read_square_from_stream;
      break;
    case '2':
      app->twobytwo = 1;
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "filter", 'f', "congrua+1", OPTION_HIDDEN, "Only show magic squares that have this type"},
  { "twobytwo", '2', 0, OPTION_HIDDEN, "Show the sum of each 2x2 region"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, 0,
  "Accept 3x3 magic squares from the standard input, and determine the structure: the congrua and the value of the center square.\vThe nine values must be separated by a comma and terminated by a newline.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_find_structure_type_t app;
  memset (&app, 0, sizeof (app));
  app.read_square = read_square_from_stream;
  app.display_square = display_square_record;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_find_structure_type (&app, stdin, stdout);
}
