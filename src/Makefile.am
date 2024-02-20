# Copyright (C) 2016, 2017, 2023, 2024 Ben Asselstine
# 
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
bin_PROGRAMS = \
	     permute-square transform-square count-squares reduce-square \
	     expand-square count-primes count-coprimes \
	     rotate-square type-square sort-square number-square \
             check-square progression-type-square display-square sq-seq sq-mid \
	     find-2sq-progressions find-2sq-progressions-sq \
	     lucas-square filter-number \
	     convert-binary-gmp-records-to-text \
             \
	     mn-seq-small mn-seq \
	     small-morgenstern-search-type-1 \
	     small-morgenstern-search-type-2 \
	     small-morgenstern-search-type-3 \
	     small-morgenstern-search-type-4 \
	     small-morgenstern-search-type-5 \
	     small-morgenstern-search-type-6 \
	     small-morgenstern-search-type-7 \
	     small-morgenstern-search-type-8 \
             \
	     mine-coprimes mine-pairs \
	     mine-3sq-progressions mine-2sq-progressions \
	     mine-progressions mine-near-progressions \
	     find-3sq-progressions-mn find-3sq-progressions \
	     find-2sq-progressions-mn find-3sq-progressions-sq \
	     find-2sq-progressions-63 \
	     find-3sq-near-progressions \
	     small-find-3sq-progressions-gutierrez \
	     small-find-3sq-progressions-sq \
	     find-3sq-progressions-gutierrez \
	     find-3sq-progressions-dist \
	     find-3sq-progressions-conrad \
	     find-3sq-progressions-kahn-kwong \
	     find-3sq-progressions-wesolowski \
	     reduce-3sq-progression filter-3sq-progression \
	     reduce-2sq-progression filter-coprime-pair \
	     nine-search 3sq-pair-search 3sq-pair-search-61 \
	     3sq-pair-search-65 3sq-pair-search-69 3sq-pair-search-68 \
	     3sq-pair-search-612 3sq-pair-search-616 3sq-pair-search-610 \
	     odd-square 2sq-search-63  3sq-search-615 3sq-pair-search-615 \
	     tuple-search-63 \
	     3sq-pair-search-615b 3sq-pair-search-67 3sq-pair-search-64 \
	     near-3sq-pair-search-616 \
	     3sq-search-coords-unfilled 3sq-search-coords \
	     \
	     siamese-square gutierrez-square check-divisors \
	     hillyer-square multiply-3sq-progression scissor-square \
	     seq-mul unique-squares mod-square msd-square \
	     combination-square \
	     split-gmp sort-gmp merge-gmp \
	     walk-3sq-progression \
	     morgenstern-search-mnpr generate-mnpr \
	     morgenstern-search fill-square gen-diag-unfilled-square \
	     no-two-same gen-middle-squares structure-square \
	     gen-six-sq gen-six-sq-small \
	     combine-pairs 2sq-search-63-small close-seven-square \
	     3sq-search-61-small cycle-square-63 zerocen 3sq-search-coords-small \
	     filter-perfect-square  count-negatives  cycle-square-62 \
	     search-61-small search-61 gen-61-center-small \
	     search-61s1-small search-61s2-small search-61s7-small \
	     search-62-small search-62 \
	     search-63-small search-63 gen-63-center gen-63-center-small \
	     search-63-medium search-63s1-small \
             search-64-small search-64 \
             search-65-small search-65 \
	     search-66-small search-66 \
	     search-67-small search-67 \
	     search-68-small search-68 \
	     search-69-small search-69 \
	     search-610-small search-610 \
	     search-611-small search-611 \
	     search-612-small search-612 \
	     search-613-small search-613 \
	     search-614-small search-614 \
             search-615-small search-615 \
             search-616-small search-616 \
	     sq-seq-finder small-sq-seq-finder gcd-square \
	     filter-prime \
	     search-progressions-small search-progressions \
	     wesolowski-62-square wesolowski-613-square hurban-square pr-seq \
	     hurban-square-small wesolowski-65-square \
	     filter-pythagorean-factors fourn1 \
	     filter-sqfree mul-63-center-small 12n1-small mine-sq

noinst_LTLIBRARIES = libmagicsquareutil.la liblinecount.la

bin_SCRIPTS = auto-transform-square uniq-squares parallel-merge-gmp

12n1_small_SOURCES = 12n1-small.c
12n1_small_LDADD = -lm libmagicsquareutil.la

filter_sqfree_SOURCES = filter-sqfree.c
filter_sqfree_LDADD = libmagicsquareutil.la -lm -lpthread

permute_square_SOURCES = permute-square.c
permute_square_LDADD = libmagicsquareutil.la -lm -lpthread

transform_square_SOURCES = transform-square.c
transform_square_LDADD = libmagicsquareutil.la -lm -lpthread

count_squares_SOURCES = count-squares.c
count_squares_LDADD = libmagicsquareutil.la -lm -lpthread

count_primes_SOURCES = count-primes.c
count_primes_LDADD = libmagicsquareutil.la -lm -lpthread

count_coprimes_SOURCES = count-coprimes.c
count_coprimes_LDADD = libmagicsquareutil.la -lm -lpthread

reduce_square_SOURCES = reduce-square.c
reduce_square_LDADD = libmagicsquareutil.la -lm -lpthread

expand_square_SOURCES = expand-square.c
expand_square_LDADD = libmagicsquareutil.la -lm -lpthread

rotate_square_SOURCES = rotate-square.c
rotate_square_LDADD = libmagicsquareutil.la -lm -lpthread

type_square_SOURCES = type-square.c
type_square_LDADD = libmagicsquareutil.la -lm -lpthread

gcd_square_SOURCES = gcd-square.c
gcd_square_LDADD = libmagicsquareutil.la -lm -lpthread

filter_perfect_square_SOURCES = filter-perfect-square.c
filter_perfect_square_LDADD = libmagicsquareutil.la -lm -lpthread

sort_square_SOURCES = sort-square.c
sort_square_LDADD = libmagicsquareutil.la -lm -lpthread

number_square_SOURCES = number-square.c
number_square_LDADD = libmagicsquareutil.la -lm -lpthread

filter_number_SOURCES = filter-number.c
filter_number_LDADD = libmagicsquareutil.la -lm -lpthread

check_square_SOURCES = check-square.c
check_square_LDADD = libmagicsquareutil.la -lm -lpthread

progression_type_square_SOURCES = progression-type-square.c
progression_type_square_LDADD = libmagicsquareutil.la -lm -lpthread

structure_square_SOURCES = structure-square.c
structure_square_LDADD = libmagicsquareutil.la -lm -lpthread

gen_six_sq_SOURCES = gen-six-sq.c
gen_six_sq_LDADD = libmagicsquareutil.la -lm -lpthread

gen_six_sq_small_SOURCES = gen-six-sq-small.c
gen_six_sq_small_LDADD = libmagicsquareutil.la -lm -lpthread

combine_pairs_SOURCES = combine-pairs.c
combine_pairs_LDADD = libmagicsquareutil.la -lm -lpthread

display_square_SOURCES = display-square.c
display_square_LDADD = libmagicsquareutil.la -lm -lpthread

sq_mid_SOURCES = sq-mid.c
sq_mid_LDADD = -lm

find_2sq_progressions_SOURCES = find-2sq-progressions.c
find_2sq_progressions_LDADD = -lm

find_2sq_progressions_63_SOURCES = find-2sq-progressions-63.c
find_2sq_progressions_63_LDADD = libmagicsquareutil.la -lm -lpthread

find_2sq_progressions_sq_SOURCES = find-2sq-progressions-sq.c
find_2sq_progressions_sq_LDADD = libmagicsquareutil.la -lm -lpthread

seq_mul_SOURCES = seq-mul.c
seq_mul_LDADD = libmagicsquareutil.la -lm -lpthread

convert_binary_gmp_records_to_text_SOURCES = convert-binary-gmp-records-to-text.c
convert_binary_gmp_records_to_text_LDADD = libmagicsquareutil.la -lm -lpthread

mn_seq_small_SOURCES = mn-seq-small.c
mn_seq_small_LDADD= -lm

mn_seq_SOURCES = mn-seq.c
mn_seq_LDADD= libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_1_SOURCES = small-morgenstern-search-type-1.c
small_morgenstern_search_type_1_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_2_SOURCES = small-morgenstern-search-type-2.c
small_morgenstern_search_type_2_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_3_SOURCES = small-morgenstern-search-type-3.c
small_morgenstern_search_type_3_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_4_SOURCES = small-morgenstern-search-type-4.c
small_morgenstern_search_type_4_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_5_SOURCES = small-morgenstern-search-type-5.c
small_morgenstern_search_type_5_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_6_SOURCES = small-morgenstern-search-type-6.c
small_morgenstern_search_type_6_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_7_SOURCES = small-morgenstern-search-type-7.c
small_morgenstern_search_type_7_LDADD = libmagicsquareutil.la -lm -lpthread

small_morgenstern_search_type_8_SOURCES = small-morgenstern-search-type-8.c
small_morgenstern_search_type_8_LDADD = libmagicsquareutil.la -lm -lpthread

mine_3sq_progressions_SOURCES = mine-3sq-progressions.c
mine_3sq_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

mine_progressions_SOURCES = mine-progressions.c
mine_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

mine_near_progressions_SOURCES = mine-near-progressions.c
mine_near_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

mine_2sq_progressions_SOURCES = mine-2sq-progressions.c
mine_2sq_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

mine_sq_SOURCES = mine-sq.c
mine_sq_LDADD = libmagicsquareutil.la -lm -lpthread

mine_coprimes_SOURCES = mine-coprimes.c
mine_coprimes_LDADD = libmagicsquareutil.la -lm -lpthread

mine_pairs_SOURCES = mine-pairs.c
mine_pairs_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_mn_SOURCES = find-3sq-progressions-mn.c
find_3sq_progressions_mn_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_wesolowski_SOURCES = find-3sq-progressions-wesolowski.c
find_3sq_progressions_wesolowski_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_near_progressions_SOURCES = find-3sq-near-progressions.c
find_3sq_near_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_sq_SOURCES = find-3sq-progressions-sq.c
find_3sq_progressions_sq_LDADD = libmagicsquareutil.la -lm -lpthread

find_2sq_progressions_mn_SOURCES = find-2sq-progressions-mn.c
find_2sq_progressions_mn_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_dist_SOURCES = find-3sq-progressions-dist.c
find_3sq_progressions_dist_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_conrad_SOURCES = find-3sq-progressions-conrad.c
find_3sq_progressions_conrad_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_kahn_kwong_SOURCES = find-3sq-progressions-kahn-kwong.c
find_3sq_progressions_kahn_kwong_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_SOURCES = find-3sq-progressions.c
find_3sq_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

small_find_3sq_progressions_gutierrez_SOURCES = small-find-3sq-progressions-gutierrez.c
small_find_3sq_progressions_gutierrez_LDADD = libmagicsquareutil.la -lm -lpthread
small_find_3sq_progressions_sq_SOURCES = small-find-3sq-progressions-sq.c
small_find_3sq_progressions_sq_LDADD = libmagicsquareutil.la -lm -lpthread

find_3sq_progressions_gutierrez_SOURCES = find-3sq-progressions-gutierrez.c
find_3sq_progressions_gutierrez_LDADD = libmagicsquareutil.la -lm -lpthread

reduce_3sq_progression_SOURCES = reduce-3sq-progression.c
reduce_3sq_progression_LDADD = libmagicsquareutil.la -lm -lpthread

filter_3sq_progression_SOURCES = filter-3sq-progression.c
filter_3sq_progression_LDADD = libmagicsquareutil.la -lm -lpthread

reduce_2sq_progression_SOURCES = reduce-2sq-progression.c
reduce_2sq_progression_LDADD = libmagicsquareutil.la -lm -lpthread

filter_coprime_pair_SOURCES = filter-coprime-pair.c
filter_coprime_pair_LDADD = libmagicsquareutil.la -lm -lpthread

lucas_square_SOURCES = lucas-square.c
lucas_square_LDADD = libmagicsquareutil.la -lm -lpthread

libmagicsquareutil_la_SOURCES=magicsquareutil.c magicsquareutil.h \
			      nine-progressions.c \
			      morgenstern.c

liblinecount_la_SOURCES=linecount.c linecount.h

nine_search_SOURCES = nine-search.c
nine_search_LDADD = libmagicsquareutil.la -lm -lpthread

3sq_pair_search_SOURCES = 3sq-pair-search.c
3sq_pair_search_LDADD = libmagicsquareutil.la -lm -lpthread

near_3sq_pair_search_616_SOURCES = near-3sq-pair-search-616.c
near_3sq_pair_search_616_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_61_SOURCES = 3sq-pair-search-61.c
3sq_pair_search_61_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_64_SOURCES = 3sq-pair-search-64.c
3sq_pair_search_64_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_65_SOURCES = 3sq-pair-search-65.c
3sq_pair_search_65_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_search_coords_unfilled_SOURCES = 3sq-search-coords-unfilled.c
3sq_search_coords_unfilled_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_search_coords_SOURCES = 3sq-search-coords.c
3sq_search_coords_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_search_coords_small_SOURCES = 3sq-search-coords-small.c
3sq_search_coords_small_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_67_SOURCES = 3sq-pair-search-67.c
3sq_pair_search_67_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_68_SOURCES = 3sq-pair-search-68.c
3sq_pair_search_68_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_69_SOURCES = 3sq-pair-search-69.c
3sq_pair_search_69_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_610_SOURCES = 3sq-pair-search-610.c
3sq_pair_search_610_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_612_SOURCES = 3sq-pair-search-612.c
3sq_pair_search_612_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_615_SOURCES = 3sq-pair-search-615.c
3sq_pair_search_615_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_615b_SOURCES = 3sq-pair-search-615b.c
3sq_pair_search_615b_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_search_615_SOURCES = 3sq-search-615.c
3sq_search_615_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

3sq_pair_search_616_SOURCES = 3sq-pair-search-616.c
3sq_pair_search_616_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

2sq_search_63_SOURCES = 2sq-search-63.c
2sq_search_63_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

tuple_search_63_SOURCES = tuple-search-63.c
tuple_search_63_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

2sq_search_63_small_SOURCES = 2sq-search-63-small.c
2sq_search_63_small_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

close_seven_square_SOURCES = close-seven-square.c
close_seven_square_LDADD = libmagicsquareutil.la liblinecount.la -lm -lpthread

odd_square_SOURCES = odd-square.c
odd_square_LDADD = libmagicsquareutil.la -lm -lpthread

siamese_square_SOURCES = siamese-square.c
siamese_square_LDADD = libmagicsquareutil.la -lm -lpthread

gutierrez_square_SOURCES = gutierrez-square.c
gutierrez_square_LDADD = libmagicsquareutil.la -lm -lpthread

check_divisors_SOURCES = check-divisors.c
check_divisors_LDADD = libmagicsquareutil.la -lm -lpthread

hillyer_square_SOURCES = hillyer-square.c
hillyer_square_LDADD = libmagicsquareutil.la -lm -lpthread

multiply_3sq_progression_SOURCES = multiply-3sq-progression.c
multiply_3sq_progression_LDADD = libmagicsquareutil.la -lm -lpthread

scissor_square_SOURCES = scissor-square.c
scissor_square_LDADD = libmagicsquareutil.la -lm -lpthread

unique_squares_SOURCES = unique-squares.c
unique_squares_LDADD = libmagicsquareutil.la -lm -lpthread

split_gmp_SOURCES = split-gmp.c
split_gmp_LDADD = libmagicsquareutil.la -lm -lpthread

sort_gmp_SOURCES = sort-gmp.c
sort_gmp_LDADD = libmagicsquareutil.la -lm -lpthread

merge_gmp_SOURCES = merge-gmp.c
merge_gmp_LDADD = libmagicsquareutil.la -lm -lpthread

mod_square_SOURCES = mod-square.c
mod_square_LDADD = libmagicsquareutil.la -lm -lpthread

msd_square_SOURCES = msd-square.c
msd_square_LDADD = libmagicsquareutil.la -lm -lpthread

combination_square_SOURCES = combination-square.c
combination_square_LDADD = libmagicsquareutil.la -lm -lpthread

walk_3sq_progression_SOURCES = walk-3sq-progression.c
walk_3sq_progression_LDADD = libmagicsquareutil.la -lm -lpthread

morgenstern_search_mnpr_SOURCES = morgenstern-search-mnpr.c
morgenstern_search_mnpr_LDADD = libmagicsquareutil.la -lm -lpthread

generate_mnpr_SOURCES = generate-mnpr.c
generate_mnpr_LDADD = libmagicsquareutil.la -lm -lpthread

morgenstern_search_SOURCES = morgenstern-search.c
morgenstern_search_LDADD = libmagicsquareutil.la -lm -lpthread

fill_square_SOURCES = fill-square.c
fill_square_LDADD = libmagicsquareutil.la -lm -lpthread

no_two_same_SOURCES = no-two-same.c
no_two_same_LDADD = libmagicsquareutil.la -lm -lpthread

gen_middle_squares_SOURCES = gen-middles.c avl.c avl.h middle-numbers.c
gen_middle_squares_LDADD = libmagicsquareutil.la -lm -lpthread

gen_diag_unfilled_square_SOURCES = gen-diag-unfilled-square.c
gen_diag_unfilled_square_LDADD = libmagicsquareutil.la -lm -lpthread

3sq_search_61_small_SOURCES = 3sq-search-61-small.c
3sq_search_61_small_LDADD = libmagicsquareutil.la -lm -lpthread

cycle_square_63_SOURCES = cycle-square-63.c
cycle_square_63_LDADD = libmagicsquareutil.la -lm -lpthread

cycle_square_62_SOURCES = cycle-square-62.c
cycle_square_62_LDADD = libmagicsquareutil.la -lm -lpthread

zerocen_SOURCES = zerocen.c
zerocen_LDADD = -lm -lpthread

search_62_SOURCES = search-62.c
search_62_LDADD = libmagicsquareutil.la -lm -lpthread

search_62_small_SOURCES = search-62-small.c
search_62_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_63_small_SOURCES = search-63-small.c
search_63_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_63s1_small_SOURCES = search-63s1-small.c
search_63s1_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_63_medium_SOURCES = search-63-medium.c
search_63_medium_LDADD = libmagicsquareutil.la -lm -lpthread

mul_63_center_small_SOURCES = mul-63-center-small.c
mul_63_center_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_63_SOURCES = search-63.c
search_63_LDADD =libmagicsquareutil.la -lm -lpthread

search_64_SOURCES = search-64.c
search_64_LDADD = libmagicsquareutil.la -lm -lpthread

search_64_small_SOURCES = search-64-small.c
search_64_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_65_SOURCES = search-65.c
search_65_LDADD = libmagicsquareutil.la -lm -lpthread

search_65_small_SOURCES = search-65-small.c
search_65_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_614_SOURCES = search-614.c
search_614_LDADD = libmagicsquareutil.la -lm -lpthread

search_614_small_SOURCES = search-614-small.c
search_614_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_615_SOURCES = search-615.c
search_615_LDADD = libmagicsquareutil.la -lm -lpthread

search_615_small_SOURCES = search-615-small.c
search_615_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_616_SOURCES = search-616.c
search_616_LDADD = libmagicsquareutil.la -lm -lpthread

search_61_SOURCES = search-61.c
search_61_LDADD = libmagicsquareutil.la -lm -lpthread

search_66_SOURCES = search-66.c
search_66_LDADD = libmagicsquareutil.la -lm -lpthread

search_66_small_SOURCES = search-66-small.c
search_66_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_67_SOURCES = search-67.c
search_67_LDADD = libmagicsquareutil.la -lm -lpthread

search_67_small_SOURCES = search-67-small.c
search_67_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_68_SOURCES = search-68.c
search_68_LDADD = libmagicsquareutil.la -lm -lpthread

search_68_small_SOURCES = search-68-small.c
search_68_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_69_SOURCES = search-69.c
search_69_LDADD = libmagicsquareutil.la -lm -lpthread

search_69_small_SOURCES = search-69-small.c
search_69_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_610_SOURCES = search-610.c
search_610_LDADD = libmagicsquareutil.la -lm -lpthread

search_610_small_SOURCES = search-610-small.c
search_610_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_611_SOURCES = search-611.c
search_611_LDADD = libmagicsquareutil.la -lm -lpthread

search_611_small_SOURCES = search-611-small.c
search_611_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_612_SOURCES = search-612.c
search_612_LDADD = libmagicsquareutil.la -lm -lpthread

search_612_small_SOURCES = search-612-small.c
search_612_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_613_SOURCES = search-613.c
search_613_LDADD = libmagicsquareutil.la -lm -lpthread

search_613_small_SOURCES = search-613-small.c
search_613_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_61_small_SOURCES = search-61-small.c
search_61_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_61s1_small_SOURCES = search-61s1-small.c
search_61s1_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_61s2_small_SOURCES = search-61s2-small.c
search_61s2_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_61s7_small_SOURCES = search-61s7-small.c
search_61s7_small_LDADD = libmagicsquareutil.la -lm -lpthread

search_616_small_SOURCES = search-616-small.c
search_616_small_LDADD =libmagicsquareutil.la -lm -lpthread

gen_63_center_SOURCES = gen-63-center.c prime-numbers.c known-63-centers.c
gen_63_center_LDADD = libmagicsquareutil.la -lm -lpthread

gen_63_center_small_SOURCES = gen-63-center-small.c prime-numbers.c known-63-centers.c
gen_63_center_small_LDADD = libmagicsquareutil.la -lm -lpthread

gen_61_center_small_SOURCES = gen-61-center-small.c
gen_61_center_small_LDADD = libmagicsquareutil.la -lm

count_negatives_SOURCES = count-negatives.c
count_negatives_LDADD = libmagicsquareutil.la -lm -lpthread

sq_seq_finder_SOURCES = sq-seq-finder.c
sq_seq_finder_LDADD = libmagicsquareutil.la -lm -lpthread

small_sq_seq_finder_SOURCES = small-sq-seq-finder.c
small_sq_seq_finder_LDADD = libmagicsquareutil.la -lm -lpthread

filter_prime_SOURCES = filter-prime.c
filter_prime_LDADD = libmagicsquareutil.la -lm -lpthread

search_progressions_SOURCES = search-progressions.c
search_progressions_LDADD = libmagicsquareutil.la -lm -lpthread

search_progressions_small_SOURCES = search-progressions-small.c
search_progressions_small_LDADD = libmagicsquareutil.la -lm -lpthread

wesolowski_62_square_SOURCES = wesolowski-62-square.c
wesolowski_62_square_LDADD = libmagicsquareutil.la -lm -lpthread

wesolowski_613_square_SOURCES = wesolowski-613-square.c
wesolowski_613_square_LDADD = libmagicsquareutil.la -lm -lpthread

wesolowski_65_square_SOURCES = wesolowski-65-square.c
wesolowski_65_square_LDADD = libmagicsquareutil.la -lm -lpthread

hurban_square_SOURCES = hurban-square.c
hurban_square_LDADD = libmagicsquareutil.la -lm -lpthread

hurban_square_small_SOURCES = hurban-square-small.c
hurban_square_small_LDADD = libmagicsquareutil.la -lm -lpthread

pr_seq_SOURCES = pr-seq.c
pr_seq_LDADD = libmagicsquareutil.la -lm -lpthread

filter_pythagorean_factors_SOURCES  = filter-pythagorean-factors.c
filter_pythagorean_factors_LDADD =  -lm libmagicsquareutil.la -lm -lpthread

fourn1_SOURCES = fourn1.c
fourn1_LDADD = libmagicsquareutil.la -lm -lpthread

EXTRA_DIST = auto-transform-square uniq-squares parallel-merge-gmp
