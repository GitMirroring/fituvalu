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
#include <argp.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "magicsquareutil.h"

struct fv_app_find_3sq_progressions_sq_t
{
  int one;
  int num_args;
  int showroot;
  int show_diff;
  int from_stdin;
  unsigned long long int num;
};

//from https://www.fq.math.ca/Papers1/43-2/paper43-2-1.pdf
static void
generate_progression (struct fv_app_find_3sq_progressions_sq_t *app, unsigned long long int *progression, unsigned long long int mtwo, unsigned long long int ntwo, FILE *out)
{
  unsigned long long int mn, twomn, m, n;
  m = sqrtl (mtwo);
  n = sqrtl (ntwo);
  mn = m * n;
  twomn = mn * 2;
  progression[0] = progression[1] - twomn;
  progression[2] = progression[1] + twomn;
}

static void
generate_progression_and_show (struct fv_app_find_3sq_progressions_sq_t *app, unsigned long long int *progression, FILE *out)
{
  unsigned long long int i, iroot, diff, limit, root;
  limit = progression[1] / 2;
  i = 1;
  while (1)
    {
      if (i > limit)
        break;

      diff = progression[1] - i;
      if (small_is_square (diff))
        {
          int show = 1;
          generate_progression (app, progression, i, diff, out);
          if (show)
            {
              if (app->showroot)
                {
                  root = sqrtl (progression[2]);
                  fprintf (out, "%llu, %llu, %llu, %llu\n", progression[0],
                           progression[1], progression[2], root);
                }
              else
                fprintf (out, "%llu, %llu, %llu\n", progression[0],
                         progression[1], progression[2]);
              if (app->one)
                break;
            }
        }
      if (i == 1)
        {
          i = 4;
          iroot = 2;
          continue;
        }
      i += iroot;
      i += iroot;
      i++;
      iroot++;
    }
  return;
}

int
fituvalu_find_3sq_progression_sq (struct fv_app_find_3sq_progressions_sq_t *app, FILE *in, FILE *out)
{
  unsigned long long int progression[3];
  if (app->from_stdin)
    {
      unsigned long long int num;
      char *line = NULL;
      size_t len = 0;
      char *end = NULL;
      ssize_t read;

      while (1)
        {
          read = getline (&line, &len, in);
          if (read == -1)
            break;
          num = strtoull (line, &end, 10);
          progression[1] = num;
          generate_progression_and_show (app, progression, out);
        }

      if (line)
        free (line);
    }
  else
    {
      progression[1] = app->num;
      generate_progression_and_show (app, progression, out);
    }
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_find_3sq_progressions_sq_t *app = (struct fv_app_find_3sq_progressions_sq_t *) state->input;
  switch (key)
    {
    case '1':
      app->one = 1;
      break;
    case 'd':
      app->show_diff = 1;
      break;
    case 'n':
      app->showroot = 0;
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 2)
        argp_error (state, "too many arguments");
      else
        {
          char *end = NULL;
          switch (app->num_args)
            {
            case 0:
              app->num = strtoull (arg, &end, 10);
              break;
            }
          app->num_args++;
        }
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    case ARGP_KEY_FINI:
      if (app->num_args == 0)
        app->from_stdin = 1;
      break;
    }
  return 0;
}

static struct argp_option
options[] =
{
  { "no-root", 'n', 0, 0, "Don't show the root of the fourth number"},
  { "show-diff", 'd', 0, 0, "Also show the diff"},
  { "one", '1', 0, 0, "Stop after finding one progression."},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[SQUARE]",
  "Find arithmetic progressions consisting of three squares given a middle SQUARE.\vWhen SQUARE is not provided, it is read from the standard input.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_find_3sq_progressions_sq_t app;
  memset (&app, 0, sizeof (app));
  app.showroot = 1;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_find_3sq_progression_sq (&app, stdin, stdout);
}
