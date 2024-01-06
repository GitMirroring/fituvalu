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
#include <sys/types.h>
#include <unistd.h>
#include <time.h>
#include <pthread.h>
#include "magicsquareutil.h"

pthread_mutex_t read_lock = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t display_lock = PTHREAD_MUTEX_INITIALIZER;

struct fv_app_filter_composite_t
{
  FILE *infile;
  int in_binary;
  int out_binary;
  unsigned long long int *divisors;
  int num_divisors;
  int minimum_matching_divisors;
  int threads;
  int progress;
  FILE *out;
  int over;
  int check_square;
};

struct thread_data_t
{
  void *data;
};

static void
run_threads (void *data, int num_threads, void* (*func)(void*))
{
  int retval;
  pthread_t threads[num_threads];
  struct thread_data_t param[num_threads];
  for (int i = 0; i < num_threads; i++)
    {
      param[i].data = data;
      //run process_perfect_square
      if ((retval = pthread_create (&threads[i], NULL, func, &param[i])))
        {
          fprintf (stderr, "can't create a thread!\n");
          return;
        }
    }
  for (int i = 0; i < num_threads; i++)
    pthread_join (threads[i], NULL);
}

static int
prime_is_fournminusone (unsigned long long i)
{
  return (i - 1) % 4 == 0;
}

static void*
process_record (void *arg)
{
  struct thread_data_t *param = (struct thread_data_t *) arg;
  struct fv_app_filter_composite_t *app =
    (struct fv_app_filter_composite_t *) param->data;
  ssize_t read;
  char *line = NULL;
  size_t len = 0;
  char *end = NULL;
  unsigned long long int i, k, limit;
  int count = 0;
  int num_lines = 0;
          
  while (1)
    {
      if (app->threads > 1)
        pthread_mutex_lock (&read_lock);
      unsigned long long int ii;
      if (app->in_binary)
        read = fread (&ii, sizeof (ii), 1, app->infile);
      else
        read = fv_getline (&line, &len, app->infile);
      if (read == -1)
        {
          if (app->threads > 1)
            pthread_mutex_unlock (&read_lock);
          break;
        }
      else if (!app->in_binary)
        ii = strtoull (line, &end, 10);
      i = ii;
      if (app->threads > 1)
        pthread_mutex_unlock (&read_lock);
      if (!app->in_binary)
        {
          if (end == NULL || *end != '\n')
            continue;
        }
      if (app->check_square)
        {
          if (small_is_square (i))
            continue;
        }
      int start = 0;
      limit = sqrtl (i);
      //limit  = i / 2;
      //limit = i + 1;
      count = 0;
      int next = 0;
      k = i;
      int primecount = 0;
      for (int j = start; j < app->num_divisors; j++)
        {
          //printf ("%llu > %llu?\n", app->divisors[j], limit);
          if (app->divisors[j] > limit)
            break;
          if (k % app->divisors[j] == 0)
            {
              //printf ("got divisor %d\n", app->divisors[j]);
              if (app->over)
                primecount++;
              if (!prime_is_fournminusone (app->divisors[j]))
                {
                  next = 1;
                  break;
                }
              //printf ("k was %d\n", k);
              k /= app->divisors[j];
              count++;
              if (count >= app->minimum_matching_divisors)
                break;
                  //printf ("k is %d, divisors[j] is %d\n", k, app->divisors[j]);
              if (k <= app->divisors[j])
                break;
            }
        }
      if (next)
        {
          next = 0;
          continue;
        }
      if (count < app->minimum_matching_divisors)
        {
          if (app->over && primecount < app->minimum_matching_divisors && k > 1)
            {
              pthread_mutex_lock (&display_lock);
              if (app->out_binary)
                fwrite (&i, sizeof (i), 1, app->out);
              else
                fprintf (app->out, "%llu\n", i);
              fflush (app->out);
              pthread_mutex_unlock (&display_lock);
            }
        continue;
        }
        
      if (!app->over)
        {
          pthread_mutex_lock (&display_lock);
          if (app->out_binary)
            fwrite (&i, sizeof (i), 1, app->out);
          else
            fprintf (app->out, "%llu\n", i);
          fflush (app->out);
          pthread_mutex_unlock (&display_lock);
        }
    }
  if (line)
    free (line);
  return NULL;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_filter_composite_t *app = (struct fv_app_filter_composite_t *) state->input;
  char *end = NULL;
  switch (key)
    {
    case 'n':
      app->check_square = 0;
      break;
    case 'O':
      app->over = 1;
      break;
    case 'i':
      app->in_binary = 1;
      break;
    case 'o':
      app->out_binary = 1;
      break;
    case 't':
      app->threads = atoi (arg);
      break;
    case 'm':
        {
          long long n = strtoull (arg, &end, 10);
          if (end == NULL || *end != '\0' || n <= 0)
            argp_error (state, "invalid value `%s' for --match option", arg);
          app->minimum_matching_divisors = n;
        }
      break;
    case ARGP_KEY_ARG:
      app->infile = fopen (arg, "r");
      if (app->infile == NULL)
        argp_error (state, "could not open `%s' for reading", arg);
      break;
    case ARGP_KEY_INIT:
      setenv ("ARGP_HELP_FMT", "no-dup-args-note", 1);
      break;
    }
  return 0;
}

extern char *prime_numbers[];
static void
load_primes (struct fv_app_filter_composite_t *app)
{
  unsigned long long int num;
  char **n = prime_numbers, *end = NULL;
  while (*n != 0)
    {
      num = strtoull (*n, &end, 10);
      if (num != 2 && num != 3)
        {
          app->divisors =
            realloc (app->divisors, (app->num_divisors + 1) *
                     sizeof (unsigned long long int));

          app->divisors[app->num_divisors] = num;
          app->num_divisors++;
        }
      *n++;
    }
}

int
fituvalu_filter_composite (struct fv_app_filter_composite_t *app)
{
  load_primes (app);
  run_threads (app, app->threads, process_record);
  return 0;
}

static struct argp_option
options[] =
{
  { "out-binary", 'o', 0, 0, "Output raw unsigned long longs instead of text"},
  { "threads", 't', "NUM", 0, "Spread the work across NUM threads"},
  { "progress", 'p', 0, OPTION_HIDDEN, "Show progress information in /tmp"},
  { "match", 'm', "NUM", 0, "Candidate must have minimum NUM divisors (Default 3)"},
  { "in-binary", 'i', 0, 0, "Input raw unsigned long longs instead of text"},
  { "over", 'O', 0, OPTION_HIDDEN, "Only show numbers with divisors that exceed our lookup table"},
  { "nocheck-square", 'n', 0, OPTION_HIDDEN, "Don't check to see if the incoming numbers are square numbers"},
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "[FILE]",
  "Read in some numbers and only show the ones that have at least 3 prime factors that are 4n+1 primes (and the number not square).\vIncoming numbers are generated with `seq 1 2 10000`, etc.  The `search-63-small' program is suitable for passing this program's output to.",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_filter_composite_t app;
  memset (&app, 0, sizeof (app));
  app.threads = 1;
  app.infile = stdin;
  app.out = stdout;
  app.minimum_matching_divisors = 3;
  app.check_square = 1;
  argp_parse (&argp, argc, argv, 0, 0, &app);
  return fituvalu_filter_composite (&app);
}

