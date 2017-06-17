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
#define _GNU_SOURCE
#include <stdio.h>
#include <gmp.h>
#include <argp.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include "magicsquareutil.h"

struct fv_app_filter_sdt_t
{
  int num_zeroes;
  int lines;
  FILE *infile;
  char *suffix;
  void (*dump_func) (mpz_t *, FILE *);
  int (*read_tuple) (FILE *, mpz_t *, char **, size_t *);
  int piece_count;
  int stdout;
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_filter_sdt_t *app = (struct fv_app_filter_sdt_t *) state->input;
  switch (key)
    {
    case 'z':
      app->num_zeroes = atoi (arg);
      break;
    case 'i':
      app->read_tuple = binary_read_three_numbers_from_stream;
      break;
    case 'O':
      app->stdout = 1;
      break;
    case 'n':
      app->piece_count = atoi (arg);
    case 'o':
      app->dump_func = display_binary_three_record;
      break;
    case 'l':
      app->lines = atoi (arg);
      break;
    case ARGP_KEY_ARG:
      if (app->infile)
        {
          if (app->suffix)
            argp_error (state, "too many arguments");
          else
            app->suffix = arg;
        }
      else
        {
          if (strcmp (arg, "-") == 0)
            app->infile = stdin;
          else
            {
              app->infile = fopen (arg, "r");
              if (!app->infile)
                argp_error (state, "could not open `%s' for reading (%m)", arg);
            }
        }
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

static FILE *
next_outfile (struct fv_app_filter_sdt_t *app)
{
  if (app->stdout)
    return stdout;

  char *fmt = NULL;
  char *f = NULL;
  asprintf (&fmt, "%%s%%0%dd", app->num_zeroes);
  if (app->suffix)
    asprintf (&f, fmt, app->suffix, app->piece_count);
  else
    asprintf (&f, fmt, "", app->piece_count);
  free (fmt);
  
  app->piece_count++;
  FILE *out = fopen (f, "w");
  free (f);
  return out;
}

int
fituvalu_filter_sdt (struct fv_app_filter_sdt_t *app)
{
  char *line = NULL;
  size_t len = 0;
  ssize_t read;
  mpz_t a[3], prev[3];

  for (int i = 0; i < 3; i++)
    {
      mpz_init (a[i]);
      mpz_init (prev[i]);
    }

  FILE *out = next_outfile (app);
  bool start = false;

  int lines = 0;
  while (1)
    {
      read = app->read_tuple (app->infile, a, &line, &len);
      lines++;
      if (read == -1)
        break;
      if (mpz_cmp (a[0], prev[0]) != 0)
        start = true;
      else if (start)
        {
          if (lines > app->lines)
            {
              if (out != stdout)
                fclose (out);
              out = next_outfile (app);
              lines = 2;
            }
          app->dump_func (prev, out);
          app->dump_func (a, out);
          start = false;
        }
      else
        app->dump_func (a, out);

      for (int i = 0; i < 3; i++)
        mpz_set (prev[i], a[i]);
    }
  if (out != stdout)
    fclose (out);

  for (int i = 0; i < 3; i++)
    {
      mpz_clear (a[i]);
      mpz_clear (prev[i]);
    }

  if (line)
    free (line);
  return 0;
}

static struct argp_option
options[] =
{
  { "lines", 'l', "NUMBER", 0, "Put NUMBER records per output file (Default 10000)"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "numeric-suffixes", 'n', "FROM", 0, "Use numeric suffixes starting at FROM"},
  { "stdout", 'O', 0, 0, "Don't split, just dump to the standard output"},
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "num-zeroes", 'z', "NUM", 0, "Suffixes have NUM leading zeroes (default 4)"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE [SUFFIX]]",
  "Filter and split the sorted the results of the `sdt' program into pieces.  Records with the same diff are not split into different files.\vRecords with unique diffs are filtered out.  If FILE is not specified, it is read from the standard input.  The output files are numbered.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_filter_sdt_t app;
  memset (&app, 0, sizeof (app));
  app.dump_func = display_three_record;
  app.read_tuple = read_three_numbers_from_stream;
  app.lines = 10000;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  if (!app.infile)
    app.infile = stdin;
  return fituvalu_filter_sdt (&app);
}
