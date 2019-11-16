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
#include <unistd.h>
#include "magicsquareutil.h"

struct fv_app_3sq_square_t
{
  int invert;
  int num_args;
  mpz_t *progression;
  int num_progression;
  void (*display_square) (mpz_t s[3][3], FILE *out);
  int (*read_square) (FILE *, mpz_t (*a)[3][3], char **, size_t *);
};


static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_3sq_square_t *app = (struct fv_app_3sq_square_t *) state->input;
  switch (key)
    {
    case 'v':
      app->invert = 1;
      break;
    case 'i':
      app->read_square = binary_read_square_from_stream;
      break;
    case 'o':
      app->display_square = display_binary_square_record;
      break;
    case ARGP_KEY_ARG:
        {
          mpz_t num;
          char *comma = strchr (arg, ',');
          if (comma)
            (*comma) = '\0';
          mpz_init (num);
          if (mpz_set_str (num, arg, 10) == 0)
            {
              int found = 0;
              for (int i = 0; i < app->num_progression; i++)
                {
                  if (mpz_cmp (app->progression[i], num) == 0)
                    {
                      found = 1;
                      break;
                    }
                }
              if (found)
                argp_error (state, "%s is a duplicate number", arg);
              app->progression = realloc (app->progression,
                                          sizeof (mpz_t) *
                                          (app->num_progression + 1));
              mpz_init_set (app->progression[app->num_progression], num);
              app->num_progression++;
            }
          mpz_clear (num);
        }
      app->num_args++;
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);

      mpz_inits (app->progression[0], app->progression[1], app->progression[2],
                 NULL);
      break;
    case ARGP_KEY_FINI:
      if (app->num_progression == 0)
        argp_error (state, "too few arguments");
      else if (app->num_progression > 9)
        argp_error (state, "too many arguments");
      break;
    }
  return 0;
}

int
fituvalu_3sq_square (struct fv_app_3sq_square_t *app, FILE *in, FILE *out)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t s[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_init (s[i][j]);

  while (1)
    {
      read = app->read_square (in, &s, &line, &len);
      if (read == -1)
        break;
      //now check if all three of our numbers are in the square or not
      int count = 0;
      for (int k = 0; k < app->num_progression; k++)
        {
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              {
                if (mpz_cmp (app->progression[k], s[i][j]) == 0)
                  count++;
              }
        }
      switch (app->invert)
        {
        case 0:
          if (count == app->num_progression)
            app->display_square (s, out);
          break;
        case 1:
          if (count != app->num_progression)
            app->display_square (s, out);
          break;
        default:
          break;
        }
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mpz_clear (s[i][j]);
  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "invert", 'v', 0, 0, "Show the squares that don't have the numbers"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "N1, N2, N3,",
  "Accept 3x3 magic squares from the standard input, and show the ones that contain the numbers N1..N3.\vThe nine values must be separated by a comma and terminated by a newline.  To filter magic squares with four or more numbers just add more arguments, up to a total of nine.  Arguments don't have to be perfect squares.",
  0
};


int
main (int argc, char **argv)
{
  struct fv_app_3sq_square_t app;
  memset (&app, 0, sizeof (app));
  app.display_square = display_square_record;
  app.read_square =  read_square_from_stream;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_3sq_square (&app, stdin, stdout);
}
