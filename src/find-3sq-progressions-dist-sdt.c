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


/*
 *
 * the square diff triangle.
 * 0,
 * 3,
 * 8, 5,
 * 15, 12, 7,
 * 24, 21, 16, 9,
 * 35, 32, 27, 20, 11,
 * 48, 45, 40, 33, 24, 13,
 * 63, 60, 55, 48, 39, 28, 15,
 * 80, 77, 72, 65, 56, 45, 32, 17,
 * 99, 96, 91, 84, 75, 64, 51, 36, 19,
 * 120, 117, 112, 105, 96, 85, 72, 57, 40, 21,
 * 143, 140, 135, 128, 119, 108, 95, 80, 63, 44, 23,
 *
 * Each row starts with +3, +5, +7, +9, etc.
 * And then that value descends horizontally by -3, -5, -7, -9, etc.
 *
 * The values in the triangle relate to one perfect square minus another
 * perfect square.  For example 4 - 1 is 3.
 *
 * The triangle is every square minus every other perfect square, with no
 * repeats.
 *
 * How to read the triangle:
 *
 * The number 19 is on row 10, column 9.
 * The tenth perfect square in the list of perfect squares is 100.
 * The ninth perfect square is 81.
 * 100 minus 81 is 19.
 *
 * The number 23 is on row 12, column 11.
 * The twelfth perfect square is 144.
 * The eleventh perfect square is 121.
 * 144 minus 121 is 23.
 *
 * You can see that the slanted angle of the triangle only goes up.
 * See it go from: 3, 5, 7, 9, 11, 13, etc.
 *
 * This means there are a finite number of perfect squares that have a diff
 * below a certain number.  
 *
 * How to walk the square diff triangle
 *
 * We want to use this triangle to find all of the pairs of squares that
 * have the given diff.
 *
 * When the last number in a row is higher than the number we're looking for,
 * we know we're done.  (All diffs will be higher after this ending point)
 *
 * For a starting point, we can just walk the values in the first column
 * until it is equal to or more than the value we're looking for.
 * (Because each row is guaranteed to only have lower values than the first
 * one.)
 * For example, if we're looking for 40, we can walk:
 * 3, 8, 15, 24, 35, 48,
 * 48 is higher than 40, so we stop here.
 * Then we look at that series of numbers:
 * 48, 45, 40
 *
 * 40! we found one pair of squares that have a diff of 40.
 *
 * We could just dumbly search all squares in all relevent squares for the
 * number 40 (see fituvalu_square_diff_triangle2), or we can walk the
 * triangle smartly to save a lot of time (fituvalu_square_diff_triangle).
 *
 * The algorithm works like this:
 * Say we're looking for 40 again, we can walk:
 * 3, 8, 15, 24, 35, 48,
 * 48 is higher than 40, so we stop here.
 *
 * Then we look at that series of numbers:
 * 48, 45, 40
 *
 * at 48 we check if we should go down a row.
 * All of the values in the next row are +15 from the values in this row.
 * So we ask the question, is 48 the number we're looking for?
 * The answer is no.
 * So we ask the next question: is 48+15 less than or equal to 40?
 * And the answer is no.
 * We move forward, to 45.
 * Is 45 the number we're looking for?  no.
 * Is 45+15 the number smaller or equal to 40? no.
 * We move forward to 40.
 * Is this the number we're looking for? YES!  move down one row.
 * We're now at 55 (40 + 15).
 * Is 55 the number we're looking for? no.
 * Is 55+17 the number we're looking for? no.
 * We move forward to 48.
 * Is 48 the number we're looking for? no.
 * Is 48+17 smaller or equal to 40? no.
 * We move forward to 39.
 * ...
 * We move forward to 28.
 * ...
 * We move forward to 15.
 * Is 15 the number we're looking for? no.
 * Is 15+17 smaller or equal to 40? yes!
 * We move down to 32
 * Check 51, check 36, move down, check 57, check 40
 * found! move down, check 63, check 44. And finish
 *
 *
 * After we have our list of row/columns that add up to 40
 * We convert the row/columns to their square numbers.
 *
 * And then finally we check to see if any of these pairs "connect" to form
 * an arithmetic progression of three squares.
 *
 * This program is a lot slower than find-3sq-progressions-dist.
 * But that tool doesn't know where to start and stop, and this one does.
 */
struct fv_app_sq_seq_t
{
  int num_args;
  mpz_t num;
  int pair_count;
};

static void
get_ith_square_num (mpz_t *max, mpz_t *sq)
{
  mpz_t num, i, root;
  mpz_inits (num, i, root, NULL);
  mpz_set_ui (i, 1);
  mpz_set_ui (root, 1);
  for (mpz_set_ui (num, 0); mpz_cmp (num, *max) < 0; mpz_add_ui (num, num, 1))
    {
      mpz_add (i, i, root);
      mpz_add (i, i, root);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (root, root, 1);
    }
  mpz_sub_ui (root, root, 1);
  mpz_sub (i, i, root);
  mpz_sub (i, i, root);
  mpz_sub_ui (i, i, 1);

  mpz_set (*sq, i);
  mpz_clears (num, i, root, NULL);
}

static void
dump_num (mpz_t *i, FILE *out)
{
  char *buf = malloc (mpz_sizeinbase (*i, 10) + 2);
  mpz_get_str (buf, 10, *i);
  fprintf (out, "%s, ", buf);
  free (buf);
}

int
show_square_diff_triangle (struct fv_app_sq_seq_t *app, mpz_t *num, FILE *out)
{
  mpz_t finish, i, j, icount, jcount, row, col;
  mpz_inits (finish, i, j, icount, jcount, row, col, NULL);
  mpz_set (finish, *num);
  mpz_set_ui (icount, 3);
  mpz_set (i, icount);
  mpz_set_ui (row, 2);
  fprintf (stdout, "#How to read the square-diff triangle:\n#\n");
  fprintf (stdout, "#  The number 19 is on row 10, column 9.\n#\n#  The tenth perfect square in the list of perfect squares is 100.\n#  The ninth perfect square is 81.\n#  100 minus 81 is 19.\n#\n");
  fprintf (stdout, "#  Some numbers (like 3360) appear on a parabolic curve, and then interect with\n#  the slanted edge of the triangle, ending the sequence.\n");
  fprintf (stdout, "#\n#  This shows that there is an end to arithmetic progressions of three perfect\n#  squares with a given diff.  This triangle is \"walked\" to find all of the\n#  instances of a given diff.\n");
  fprintf (stdout, "0,\n");
  while (1)
    {
      mpz_set_ui (jcount, 3);
      mpz_set (j, i);
      mpz_set_ui (col, 1);
      while (1)
        {
          dump_num (&j, stdout);
          mpz_sub (j, j, jcount);
          if (mpz_cmp (j, icount) < 0)
            break;
          mpz_add_ui (jcount, jcount, 2);
          mpz_add_ui (col, col, 1);
        }
      fprintf (stdout, "\n");
      mpz_add (j, j, jcount);
      if (mpz_cmp (j, finish) >= 0)
        break;
      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  mpz_clears (finish, i, j, icount, jcount, row, col, NULL);
  return 0;
}

struct pair_t
{
  mpz_t first;
  mpz_t second;
};

int
fituvalu_square_diff_triangle2 (struct fv_app_sq_seq_t *app, mpz_t *num, FILE *out)
{
  int count = 0;
  mpz_t finish, i, j, icount, jcount, row, col, colmatch;
  mpz_inits (finish, i, j, icount, jcount, row, col, colmatch, NULL);
  mpz_set (finish, *num);
  mpz_set_ui (icount, 3);
  mpz_set (i, icount);
  mpz_set_ui (row, 2);
  struct pair_t *pairs = NULL;
  int num_pairs = 0;
  while (1)
    {
      if (mpz_cmp (i, finish) > 0)
        break;
      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  while (1)
    {
      mpz_set_ui (jcount, 3);
      mpz_set (j, i);
      mpz_set_ui (col, 1);
      mpz_set_ui (colmatch, 0);
      while (1)
        {
          if (mpz_cmp (j, finish) == 0)
            {
              count++;
              pairs = realloc (pairs, sizeof (struct pair_t) *(num_pairs + 1));
              mpz_inits (pairs[num_pairs].first, pairs[num_pairs].second, NULL);
              get_ith_square_num (&col, &pairs[num_pairs].first);
              get_ith_square_num (&row, &pairs[num_pairs].second);
              num_pairs++;
              mpz_set (colmatch, col);
            }
          mpz_sub (j, j, jcount);
          if (mpz_cmp (j, icount) < 0)
            break;
          mpz_add_ui (jcount, jcount, 2);
          mpz_add_ui (col, col, 1);
        }

      mpz_add (j, j, jcount);
      if (mpz_cmp (j, finish) >= 0)
        break;
      //okay, is the colmatch/col > 90%?
      if (mpz_cmp_ui (colmatch, 0) > 0)
        {
          //printf("%d/%d\n", mpz_get_ui (colmatch), mpz_get_ui (col));
          mpf_t p, q, r;
          mpf_inits (p, q, r, NULL);
          mpf_set_z (q, colmatch);
          mpf_set_z (r, col);
          mpf_div (p, q, r);
          mpf_mul_ui (p, p, 100);
          mpz_set_f (colmatch, p);
          mpf_clears (p, q, r, NULL);
          if (mpz_cmp_ui (colmatch, 88) >= 0)
            break;
        }


      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  //does column 2 appear anywhere in column 1?
  int m = 0;
  mpz_t root;
  mpz_init (root);
  for (int k = 0; k < num_pairs; k++)
    {
      for (int l = m; l < num_pairs; l++)
        {
          if (mpz_cmp (pairs[k].second, pairs[l].first) == 0)
            {
              dump_num (&pairs[k].first, stdout);
              dump_num (&pairs[l].first, stdout);
              dump_num (&pairs[l].second, stdout);
              mpz_sqrt (root, pairs[l].second);
              dump_num (&root, stdout);
              fprintf (stdout, "\n");
              fflush (stdout);
              m = l;
              break;
            }
          else if (mpz_cmp (pairs[k].second, pairs[l].first) < 0)
            {
            m = l;
            break;
            }
        }
    }
  mpz_clear (root);

  for (int k = 0; k < num_pairs; k++)
    mpz_clears (pairs[k].first, pairs[k].second, NULL);
  mpz_clears (finish, i, j, icount, jcount, row, col, colmatch, NULL);
  return 0;
}

static void
convert_to_squares (struct pair_t *pairs, int num_pairs)
{
  for (int i = 0; i < num_pairs; i++)
    {
      mpz_mul (pairs[i].first, pairs[i].first, pairs[i].first);
      mpz_mul (pairs[i].second, pairs[i].second, pairs[i].second);
    }
  /*
  int j = 0, k = 0;
  mpz_t num, i, root;
  mpz_inits (num, i, root, NULL);
  mpz_set_ui (num, 0);
  mpz_set_ui (i, 1);
  mpz_set_ui (root, 1);
  while (1)
    {
      mpz_add_ui (num, num, 1);
      if (j < num_pairs && mpz_cmp (num, pairs[j].first) == 0)
        {
          mpz_set (pairs[j].first, i);
          j++;
        }
      if (k < num_pairs && mpz_cmp (num, pairs[k].second) == 0)
        {
          mpz_set (pairs[k].second, i);
          k++;
        }
      if (k == num_pairs && j == num_pairs)
        break;
      mpz_add (i, i, root);
      mpz_add (i, i, root);
      mpz_add_ui (i, i, 1);
      mpz_add_ui (root, root, 1);
    }

  mpz_clears (num, i, root, NULL);
  */
}

int
fituvalu_square_diff_triangle (struct fv_app_sq_seq_t *app, mpz_t *num, FILE *out)
{
  int count = 0;
  mpz_t finish, i, j, icount, jcount, row, col, next, root;
  mpz_inits (finish, i, j, icount, jcount, row, col, next, root, NULL);
  mpz_set (finish, *num);
  mpz_set_ui (icount, 3);
  mpz_set (i, icount);
  mpz_set_ui (row, 2);
  struct pair_t *pairs = NULL;
  int num_pairs = 0;

  mpz_sqrt (root, finish);
  mpz_t rootplus2;
  mpz_init (rootplus2);
  mpz_add_ui (rootplus2, root, 2);
  mpz_mul (i, root, rootplus2);
  mpz_sub_ui (rootplus2, rootplus2, 1);
  mpz_sub_ui (root, root, 1);
  mpz_mul (j, root, rootplus2);
  mpz_clear (rootplus2);
  mpz_sub (icount, i, j);
  mpz_set (row, root);
  mpz_add_ui (row, row, 2);
  /*
  while (1)
    {
      if (mpz_cmp (i, finish) >= 0)
        break;
      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  printf("i is %d\n", mpz_get_ui (i));
  printf("icount is %d\n", mpz_get_ui (icount));
  printf("row is %d\n", mpz_get_ui (row));
  */

  //instead of checking every cell for FINISH, we take shortcuts by checking
  //the row beneath us for a lower or equal value than FINISH
  while (1)
    {
      mpz_set_ui (jcount, 3);
      mpz_set (j, i);
      mpz_set_ui (col, 1);
      while (1)
        {
          if (mpz_cmp (j, finish) == 0)
            {
              count++;
              pairs = realloc (pairs, sizeof (struct pair_t) * (num_pairs + 1));
              mpz_inits (pairs[num_pairs].first, pairs[num_pairs].second, NULL);
              mpz_set (pairs[num_pairs].first, col);
              mpz_set (pairs[num_pairs].second, row);
              num_pairs++;
            }
          mpz_add (next, j, icount);
          mpz_add_ui (next, next, 2);
          //printf("next is %d\n", mpz_get_ui (next));
          if (mpz_cmp (next, finish) <= 0)
            {
              mpz_add_ui (icount, icount, 2);
              mpz_add (i, i, icount);
              //printf("shortcut, yay!\n");
              mpz_add_ui (row, row, 1);
              mpz_set (j, next);
              continue;
            }

          mpz_sub (j, j, jcount);
          if (mpz_cmp (j, icount) < 0)
            break;
          mpz_add_ui (jcount, jcount, 2);
          mpz_add_ui (col, col, 1);
        }

      break;
      mpz_add (j, j, jcount);
      if (mpz_cmp (j, finish) >= 0)
        break;

      mpz_add_ui (icount, icount, 2);
      mpz_add (i, i, icount);
      mpz_add_ui (row, row, 1);
    }
  if (app->pair_count)
    {
      fprintf (stdout, "%d\n", num_pairs);
    }
  //convert the row/columns to squares
  /*
  for (int k = 0; k < num_pairs; k++)
    {
              dump_num (&pairs[k].first, stdout);
              dump_num (&pairs[k].second, stdout);
              fprintf (stdout, "\n");
    }
    */
  convert_to_squares (pairs, num_pairs);
  /*
  for (int k = 0; k < num_pairs; k++)
    {
              dump_num (&pairs[k].first, stdout);
              dump_num (&pairs[k].second, stdout);
              fprintf (stdout, "\n");
    }
  */

  //does column 2 appear anywhere in column 1?
  int m = 0;
  for (int k = 0; k < num_pairs; k++)
    {
      for (int l = m; l < num_pairs; l++)
        {
          if (mpz_cmp (pairs[k].second, pairs[l].first) == 0)
            {
              dump_num (&pairs[k].first, stdout);
              dump_num (&pairs[l].first, stdout);
              dump_num (&pairs[l].second, stdout);
              mpz_sqrt (root, pairs[l].second);
              dump_num (&root, stdout);
              fprintf (stdout, "\n");
              fflush (stdout);
              m = l;
              break;
            }
          else if (mpz_cmp (pairs[k].second, pairs[l].first) < 0)
            {
              m = l;
              break;
            }
        }
    }

  for (int k = 0; k < num_pairs; k++)
    mpz_clears (pairs[k].first, pairs[k].second, NULL);
  mpz_clears (finish, i, j, icount, jcount, row, col, next, root, NULL);
  return 0;
}

static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  struct fv_app_sq_seq_t *app = (struct fv_app_sq_seq_t *) state->input;
  switch (key)
    {
    case 'p':
      app->pair_count = 1;
      break;
    case 't':
        {
          mpz_t num;
          if (arg)
            {
              if (arg[0] == '=')
                arg[0] = ' ';
              if (atoi (arg) > 0)
                mpz_init_set_str (num, arg, 10);
              else
                mpz_init_set_ui (num, 27);
            }
          else
            mpz_init_set_ui (num, 27);
          show_square_diff_triangle (app, &num, stdout);
          mpz_clear (num);
          exit (0);
        }
      break;
    case ARGP_KEY_ARG:
      if (app->num_args == 1)
        argp_error (state, "too many arguments");
      else
        {
          mpz_set_str (app->num, arg, 10);
          app->num_args++;
        }
      break;
    case ARGP_KEY_NO_ARGS:
      argp_error (state, "missing argument.");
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
  { "show-triangle", 't', "NUM", OPTION_ARG_OPTIONAL, "Show the square diff triangle"},
  { "show-pair-count", 'p', 0, 0, "Show the number of square-pairs that have a difference of DISTANCE" },
  { 0 }
};

static struct argp
argp =
{
  options, parse_opt, "DISTANCE\n--show-triangle",
  "Generate arithmetic progressions of three squares, that are DISTANCE apart.\vThis program finds all arithmetic progressions with the given DISTANCE by using a square-diff triangle (use -t to see the triangle.)",
  0
};

int
main (int argc, char **argv)
{
  struct fv_app_sq_seq_t app;
  memset (&app, 0, sizeof (app));
  argp_parse (&argp, argc, argv, 0, 0, &app);
  fituvalu_square_diff_triangle (&app, &app.num, stdout);
    /*
  mpz_t i, finish;
  mpz_inits (i, finish, NULL);
  mpz_set (finish, app.num);
  for (mpz_set_ui (i, 24); mpz_cmp (i, finish) <= 0; mpz_add_ui (i, i, 24))
    {
      fituvalu_square_diff_triangle (&app, &i, stdout);
    }
  mpz_clears (i, finish, NULL);
  */

  return 0;
}
