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

struct fv_app_find_3sq_sdt_t
{
  int showdiff;
  int showroot;
  FILE *infile;
  void (*dump_func) (mpz_t *, mpz_t *, FILE *);
  int (*read_tuple) (FILE *, mpz_t *, char **, size_t *);
};

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_find_3sq_sdt_t *app = (struct fv_app_find_3sq_sdt_t *) state->input;
  switch (key)
    {
    case 'd':
      app->showdiff = 1;
      break;
    case 'n':
      app->showroot = 0;
      break;
    case 'i':
      app->read_tuple = binary_read_three_numbers_from_stream;
      break;
    case 'o':
      app->dump_func = display_binary_three_record_with_root;
      break;
    case ARGP_KEY_ARG:
      if (app->infile)
        argp_error (state, "too many arguments");
      else
        {
          if (strcmp (arg, "-") == 0)
            app->infile = stdin;
          else
            app->infile = fopen (arg, "r");
        }
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

struct tuple_t
{
  mpz_t diff;
  mpz_t square1;
  mpz_t square2;
};

static void
add_record (struct tuple_t **records, int *num_records, mpz_t *a)
{
  (*num_records)++;
  *records = realloc (*records, sizeof (struct tuple_t) * *num_records);
  mpz_init_set ((*records)[(*num_records) - 1].diff, a[0]);
  mpz_init_set ((*records)[(*num_records) - 1].square1, a[1]);
  mpz_init_set ((*records)[(*num_records) - 1].square2, a[2]);
}

static void
process_records (struct fv_app_find_3sq_sdt_t *app, struct tuple_t *records, int num_records, FILE *out)
{
  if (num_records < 4)
    return;
  //does column 2 appear anywhere in column 1?
  int m = 0;
  mpz_t root, a[3];
  mpz_init (root);
  for (int i = 0; i < 3; i++)
    mpz_init (a[i]);
  mpz_set_ui (root, 0);
  for (int k = 0; k < num_records; k++)
    {
      for (int l = m; l < num_records; l++)
        {
          if (mpz_cmp (records[k].square2, records[l].square1) == 0)
            {
              mpz_mul (a[2], records[k].square1, records[k].square1);
              mpz_mul (a[1], records[l].square1, records[l].square1);
              mpz_mul (a[0], records[l].square2, records[l].square2);
              if (app->showroot)
                mpz_set (root, records[k].square1);
              if (app->showdiff)
                {
                  if (app->dump_func == display_binary_three_record_with_root)
                    display_binary_number (&records[k].diff, out);
                  else
                    {
                      char buf[mpz_sizeinbase (records[k].diff, 10) + 2];
                      mpz_get_str (buf, 10, records[k].diff);
                      fprintf (out, "%s, ", buf);
                    }
                }
              app->dump_func (a, &root, out);
              m = l;
              break;
            }
          else if (mpz_cmp (records[k].square2, records[l].square1) < 0)
            {
              m = l;
              break;
            }
        }
    }
  for (int i = 0; i < 3; i++)
    mpz_clear (a[i]);
  mpz_clear (root);
}

int
fituvalu_find_3sq_sdt (struct fv_app_find_3sq_sdt_t *app)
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

  FILE *out = stdout;
  bool start = false;
  int num_records = 0;
  struct tuple_t *records = NULL;

  while (1)
    {
      read = app->read_tuple (app->infile, a, &line, &len);
      if (read == -1)
        break;
      if (mpz_cmp (a[0], prev[0]) != 0)
        {
          if (num_records)
            {
              process_records (app, records, num_records, out);
              for (int i = 0; i < num_records; i++)
                {
                  mpz_clear (records[i].diff);
                  mpz_clear (records[i].square1);
                  mpz_clear (records[i].square2);
                }
              free (records);
              records = NULL;
              num_records = 0;
            }
          start = true;
        }
      else if (start)
        {
          add_record (&records, &num_records, prev);
          add_record (&records, &num_records, a);
          start = false;
        }
      else
        add_record (&records, &num_records, a);

      for (int i = 0; i < 3; i++)
        mpz_set (prev[i], a[i]);
    }
  if (num_records)
    {
      process_records (app, records, num_records, out);
      for (int i = 0; i < num_records; i++)
        {
          mpz_clear (records[i].diff);
          mpz_clear (records[i].square1);
          mpz_clear (records[i].square2);
        }
      free (records);
      records = NULL;
      num_records = 0;
    }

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
  { "in-binary", 'i', 0, 0, "Input raw GMP numbers instead of text"},
  { "out-binary", 'o', 0, 0, "Output raw GMP numbers instead of text"},
  { "no-root", 'n', 0, 0, "Don't show the root of the fourth number"},
  { "show-diff", 'd', 0, 0, "Also show the diff"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Find three square progressions from the sorted results of the sdt program.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_find_3sq_sdt_t app;
  memset (&app, 0, sizeof (app));
  app.dump_func = display_three_record_with_root;
  app.read_tuple = read_three_numbers_from_stream;
  app.showroot = 1;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  if (!app.infile)
    app.infile = stdin;
  return fituvalu_find_3sq_sdt (&app);
}
