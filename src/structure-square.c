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
  int dist;
  int minmax;
};

static void
convert_mpf_text (char *buf, FILE *out)
{
  char *s = strdup (buf);
  //-0.225072074826084296873e-1
  if (buf[0] == '-')
    fprintf (out, "-");
  char *e = strchr (s, 'e');
  char *dot = strchr (s, '.');
  if (e && dot)
    {
      dot++;
      char *ptr = dot;
      *e = '\0';
      e++;
      int numzeroes = atoi (e);
      if (numzeroes > 0)
        {
          for (int i = 0; i < numzeroes; i++)
            {
              fprintf (out, "%c", *ptr);
              ptr++;
            }
          fprintf (out, ".%s", ptr);
        }
      else if (numzeroes < 0)
        {
          numzeroes *= -1;
          fprintf (out, "0.");
          for (int i = 0; i < numzeroes; i++)
            fprintf (out, "0");
          fprintf (out, "%s", ptr);
        }
      else
        {
          fprintf (out, "0.%s", ptr);
        }
    }
  else
    fprintf (out, "%s", s);
  free (s);
}

static void
dump_float2 (mpf_t num, FILE *out)
{
  char *buf = NULL;
  size_t sizbuf = 0;
  FILE *mem = open_memstream (&buf, &sizbuf);
  mpf_out_str (mem, 10, 0, num);
  fclose (mem);
  convert_mpf_text (buf, out);
  free (buf);
}

static void
show_minmax (struct fv_app_find_structure_type_t *app, mpz_t s[3][3], FILE *out)
{
  mpz_t mi, ma, sum;
  mpz_inits (mi, ma, sum, NULL);
  magic_square_get_magic_number (s, &sum);
  magic_square_get_lowest_number (s, &mi);
  magic_square_get_largest_number (s, &ma);
  mpf_t mif, maf, suf;
  mpf_inits (mif, maf, suf, NULL);
  mpf_set_z (suf, sum);
  mpf_set_z (mif, mi);
  mpf_set_z (maf, ma);
  mpf_div (maf, maf, suf);
  mpf_div (mif, mif, suf);
  display_textual_number_no_newline (sum, out);
  fprintf (out, ", ");
  dump_float2 (mif, out);
  fprintf (out, ", ");
  dump_float2 (maf, out);
  fprintf (out, ",\n");
  mpf_clears (mif, maf, suf, NULL);
  mpz_clears (mi, ma, sum, NULL);
  return;
}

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

static int
is_right_side_up (mpz_t (*s)[3][3])
{
  int ret = 0;
  mpz_t diff1, diff2, diff3;
  mpz_inits (diff1, diff2, diff3, NULL);
  mpz_sub (diff1, (*s)[1][1], (*s)[0][0]);
  mpz_sub (diff2, (*s)[1][0], (*s)[0][2]);
  mpz_sub (diff3, (*s)[0][1], (*s)[2][0]);
  if (mpz_cmp (diff1, diff2) == 0 &&
      mpz_cmp (diff2, diff3) == 0 &&
      mpz_cmp_ui (diff1, 0) > 0)
    ret = 1;
  mpz_clears (diff1, diff2, diff3, NULL);
  return ret;
}

static void
rotate_right_side_up (mpz_t (*s)[3][3])
{
  for (int l = 0; l < 4; l++)
    {
      rotate_square (s);
      if (is_right_side_up (s))
        return;
    }
  flip_square_horizontally (s);
  for (int l = 0; l < 4; l++)
    {
      rotate_square (s);
      if (is_right_side_up (s))
        return;
    }
  flip_square_vertically (s);
  for (int l = 0; l < 4; l++)
    {
      rotate_square (s);
      if (is_right_side_up (s))
        return;
    }
}

static int
square_matcher (int ar[5][2], int sq[3][3], mpz_t (*s)[3][3], int mul)
{
  int ret = 0;
  for (int i = 0; i < 5; i++)
    if (!sq[ar[i][0]][ar[i][1]])
      return ret;
  ret = 1;

  mpz_t diff, diff2;
  mpz_inits (diff, diff2, NULL);

  mpz_sub (diff, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
  mpz_sub (diff2, (*s)[ar[2][0]][ar[2][1]], (*s)[ar[1][0]][ar[1][1]]);
  if (mpz_cmp (diff, diff2) != 0)
    ret = 0;
  else
    {
      mpz_sub (diff, (*s)[ar[3][0]][ar[3][1]], (*s)[ar[4][0]][ar[4][1]]);

      mpz_mul_ui (diff2, diff2, mul); //was dist
      if (mpz_cmp (diff2, diff) != 0)
        ret = 0;
    }
  mpz_clears (diff, diff2, NULL);
  return ret;
}

static void
dump_closeness (FILE *out, mpz_t dist, mpz_t num)
{
//  display_textual_number_no_newline (num, out);
 // fprintf (out, ", ");
  mpf_t n, d, r;
  mpf_inits (n, d, r, NULL);
  mpf_set_z (n, num);
  mpf_set_z (d, dist);
  mpf_mul (d, d, d);
  mpf_div (r, n, d);
  //mpz_t dd;
  //mpz_init (dd);
  //mpz_mul (dd, dist, dist);
  //display_textual_number_no_newline (dd, out);
  //mpz_clear (dd);
  //fprintf (out, ", ");
  dump_float2 (r, out);
  //fprintf (out, "\n");
  mpf_clears (n, d, r, NULL);
}

static int
check (int ar[5][2], int mul, int sq[3][3], mpz_t (*s)[3][3], mpz_t *result)
{
  int found = 0;
  if (square_matcher (ar, sq, s, mul))
    {
      found = 1;
      mpz_set ((*result), (*s)[ar[3][0]][ar[3][1]]);
    }
  return found;
}

static int
get_dist_type (mpz_t (*s)[3][3], int sq[3][3], int *d, int *c, mpz_t *dist, mpz_t *result)
{
    {
      int ar[5][2] = {{2,1}, {1,1}, {0,1}, {2,2}, {0,2}}; //d1c1
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 1;
          return 1;
        }
    }
    {
      int ar[5][2] = {{2,1}, {1,1}, {0,1}, {2,0}, {0,0}}; // d1c2
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 2;
          return 1;
        }
    }
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {0,1}, {2,0}}; // d1c3
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 3;
          return 1;
        }
      
    }
    {
      int ar[5][2] = {{1,2}, {2,0}, {0,1}, {0,2}, {2,1}}; // d1c4
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 4;
          return 1;
        }
    }
    {
      int ar[5][2] = {{1,2}, {2,0}, {0,1}, {1,1}, {0,0}}; // d1c5
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 5;
          return 1;
        }
    }
    {
      int ar[5][2] = {{1,2}, {2,0}, {0,1}, {2,2}, {1,1}}; // d1c6
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 6;
          return 1;
        }
    }
    {
      int ar[5][2] = {{0,0}, {1,1}, {2,2}, {0,2}, {2,1}}; // d1c7
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 7;
          return 1;
        }
    }
    {
      int ar[5][2] = {{0,0}, {1,1}, {2,2}, {0,1}, {2,0}}; // d1c8
      if (check (ar, 1, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 1;
          *c = 8;
          return 1;
        }
    }

    {
      int ar[5][2] = {{0,0}, {1,1}, {2,2}, {0,1}, {1,2}}; // d2c1
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 1;
          return 1;
        }
    }
    {
      int ar[5][2] = {{0,0}, {1,1}, {2,2}, {1,0}, {2,1}}; // d2c2
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 2;
          return 1;
        }
    }
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {0,1}, {1,2}}; // d2c3
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 3;
          return 1;
        }
    }
    {
      int ar[5][2] = {{1,0}, {2,2}, {0,1}, {1,2}, {2,1}}; // d2c4
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 4;
          return 1;
        }
    }
    {
      int ar[5][2] = {{2,1}, {0,2}, {1,0}, {2,2}, {0,0}}; // d2c5
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 5;
          return 1;
        }
    }
    {
      int ar[5][2] = {{1,2}, {2,0}, {0,1}, {2,2}, {0,0}}; // d2c6
      if (check (ar, 2, sq, s, result))
        {
          mpz_sub (*dist, (*s)[ar[1][0]][ar[1][1]], (*s)[ar[0][0]][ar[0][1]]);
          *d = 2;
          *c = 6;
          return 1;
        }
    }
  return 0;
}

static void
dump_null_record (FILE *out)
{
  fprintf (out, "d0c0,\n");
  return;
}

static void
show_dist (struct fv_app_find_structure_type_t *app, mpz_t (*s)[3][3], FILE *out)
{
  int sq[3][3];
  int num_squares = 0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      if (mpz_perfect_square_p ((*s)[i][j]))
        num_squares++;

  if (num_squares < 5)
    {
      dump_null_record (out);
      return;
    }
  if (!is_magic_square (*s, 1))
    {
      dump_null_record (out);
      return;
    }

  mpz_t result, dist;
  mpz_inits (result, dist, NULL);

  int results[2][8];
  memset (results, 0, sizeof (results));
  for (int q = 0; q < 12; q++)
    {
      switch (q)
        {
        case 0: break;
        case 1: rotate_square (s); break;
        case 2: rotate_square (s); break;
        case 3: rotate_square (s); break;
        case 4: rotate_square (s); flip_square_vertically (s); break;
        case 5: rotate_square (s); break;
        case 6: rotate_square (s); break;
        case 7: rotate_square (s); break;
        case 8: rotate_square (s); flip_square_horizontally (s); break;
        case 9: rotate_square (s); break;
        case 10: rotate_square (s); break;
        case 11: rotate_square (s); break;
        }
  
      memset (sq, 0, sizeof (sq));
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          sq[i][j] = mpz_perfect_square_p ((*s)[i][j]);
  
      int d, c;
      if (get_dist_type (s, sq, &d, &c, &dist, &result))
        {
          if (results[d-1][c-1] == 0)
            {
              dump_closeness (out, dist, result);
              fprintf (out, ", d%dc%d, ", d, c);
            }
          results[d-1][c-1]++;
        }
    }
  mpz_clears (result, dist, NULL);

  int num = 0;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 8; j++)
      num += results[i][j];

  if (num == 0)
    {
      dump_null_record (out);
      return;
    }
  /*
  for (int i = 0; i < 8; i++)
    if (results[0][i])
      fprintf (out, "d1c%d, ", i+1);
  for (int i = 0; i < 6; i++)
    if (results[1][i])
      fprintf (out, "d2c%d, ", i+1);
  */
  fprintf (out, "\n");

  return;
}

int
fituvalu_find_structure_type (struct fv_app_find_structure_type_t *app, FILE *in, FILE *out)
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
      if (is_magic_square (s, 1))
        {
          if (app->filter && app->dist)
            ;
          else if (app->filter && !app->dist)
            ;
          else if (app->minmax)
            show_minmax (app, s, out);
          else if (app->twobytwo)
            show_twobytwo (app, s, out);
          else if (app->dist)
            show_dist (app, &s, out);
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
    case 'm':
      app->minmax = 1;
      break;
    case 'd':
      app->dist = 1;
      break;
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
  { "dist", 'd', 0, OPTION_HIDDEN, "Show how far we had to iterate (for fives or better)"},
  { "min-max", 'm', 0, OPTION_HIDDEN, "Show min and max values as a percent of the magic number"},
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
  is_magic_square_init ();
  return fituvalu_find_structure_type (&app, stdin, stdout);
}
