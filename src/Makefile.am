# Copyright (C) 2016, 2017 Ben Asselstine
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
	     small-step-progression-1 step-progression-1 \
             small-step-progression-2 step-progression-2 \
	     small-step-progression-3 step-progression-3 \
	     small-step-progression-4 step-progression-4 \
	     small-reverse-step-progression-1 reverse-step-progression-1 \
	     small-fulcrum-progression-1 fulcrum-progression-1 \
	     small-fulcrum-progression-2 fulcrum-progression-2 \
	     small-fulcrum-progression-3 fulcrum-progression-3 \
	     small-fulcrum-progression-4 fulcrum-progression-4 \
	     small-fulcrum-progression-5 fulcrum-progression-5 \
	     small-reverse-fulcrum-progression-1 reverse-fulcrum-progression-1 \
             \
	     permute-square transform-square count-squares reduce-square \
	     expand-square count-primes count-coprimes \
	     rotate-square type-square sort-square number-square \
             check-square progression-type-square display-square sq-seq \
	     find-2sq-progressions find-2sq-progressions-sq \
	     4sq complete-4sq-progression gen-progression lucas-square \
	     convert-binary-gmp-records-to-text morgenstern-five-type \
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
	     mine-coprimes \
	     mine-3sq-progressions mine-2sq-progressions \
	     mine-progressions mine-near-progressions \
	     find-3sq-progressions-mn find-3sq-progressions \
	     find-2sq-progressions-mn find-3sq-progressions-sq \
	     find-3sq-near-progressions \
	     small-find-3sq-progressions-gutierrez \
	     small-find-3sq-progressions-sq \
	     find-3sq-progressions-gutierrez \
	     find-3sq-progressions-dist \
	     find-3sq-progressions-conrad \
	     find-3sq-progressions-kahn-kwong \
	     complete-3sq-progression reduce-3sq-progression \
	     reduce-2sq-progression filter-coprime-pair \
	     nine-search 3sq-pair-search 3sq-pair-search-61 \
	     3sq-pair-search-65 3sq-pair-search-69 3sq-pair-search-68 \
	     3sq-pair-search-612 3sq-pair-search-616 3sq-pair-search-610 \
	     odd-square 2sq-search-63  3sq-search-615 3sq-pair-search-615 \
	     3sq-pair-search-615b 3sq-pair-search-67 3sq-pair-search-64 \
	     near-3sq-pair-search-616 \
	     3sq-search-coords-unfilled 3sq-search-coords \
	     \
	     siamese-square gutierrez-square check-divisors \
	     hillyer-square multiply-3sq-progression scissor-square \
	     seq-mul unique-squares mod-square \
	     combination-square \
	     split-gmp sort-gmp merge-gmp \
	     walk-3sq-progression \
	     morgenstern-search-mnpr generate-mnpr \
	     find-squares-for-sum \
	     morgenstern-search fill-square gen-diag-unfilled-square \
	     no-two-same gen-middle-squares structure-square \
	     gen-six-sq gen-six-sq-small \
	     mn-expand 2sq-search-63-small close-seven-square \
	     3sq-search-61-small cycle-square-63 zerocen 3sq-search-coords-small \
	     filter-perfect-square  count-negatives  \
	     search-61-small search-61 \
	     search-62-small search-62 \
	     search-63-small search-63 gen-63-center gen-63-center-small \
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
	     count-unique-factors filter-prime \
	     search-progressions-small search-progressions

noinst_LTLIBRARIES = libmagicsquareutil.la liblinecount.la

bin_SCRIPTS = auto-transform-square uniq-squares parallel-merge-gmp

small_step_progression_1_SOURCES = small-step-progression-1.c
small_step_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

step_progression_1_SOURCES = step-progression-1.c
step_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

small_step_progression_2_SOURCES = small-step-progression-2.c
small_step_progression_2_LDADD = -lm libmagicsquareutil.la -lpthread

step_progression_3_SOURCES = step-progression-3.c
step_progression_3_LDADD = -lm libmagicsquareutil.la -lpthread

small_step_progression_3_SOURCES = small-step-progression-3.c
small_step_progression_3_LDADD = -lm libmagicsquareutil.la -lpthread

step_progression_4_SOURCES = step-progression-4.c
step_progression_4_LDADD = -lm libmagicsquareutil.la -lpthread

small_step_progression_4_SOURCES = small-step-progression-4.c
small_step_progression_4_LDADD = -lm libmagicsquareutil.la -lpthread

step_progression_2_SOURCES = step-progression-2.c
step_progression_2_LDADD = -lm libmagicsquareutil.la -lpthread

small_reverse_step_progression_1_SOURCES = small-reverse-step-progression-1.c
small_reverse_step_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

reverse_step_progression_1_SOURCES = reverse-step-progression-1.c
reverse_step_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

small_fulcrum_progression_1_SOURCES = small-fulcrum-progression-1.c
small_fulcrum_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

fulcrum_progression_1_SOURCES = fulcrum-progression-1.c
fulcrum_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

small_fulcrum_progression_2_SOURCES = small-fulcrum-progression-2.c
small_fulcrum_progression_2_LDADD = -lm libmagicsquareutil.la -lpthread

fulcrum_progression_2_SOURCES = fulcrum-progression-2.c
fulcrum_progression_2_LDADD = -lm libmagicsquareutil.la -lpthread

small_fulcrum_progression_3_SOURCES = small-fulcrum-progression-3.c
small_fulcrum_progression_3_LDADD = -lm libmagicsquareutil.la -lpthread

fulcrum_progression_3_SOURCES = fulcrum-progression-3.c
fulcrum_progression_3_LDADD = -lm libmagicsquareutil.la -lpthread

small_fulcrum_progression_4_SOURCES = small-fulcrum-progression-4.c
small_fulcrum_progression_4_LDADD = -lm libmagicsquareutil.la -lpthread

fulcrum_progression_4_SOURCES = fulcrum-progression-4.c
fulcrum_progression_4_LDADD = -lm libmagicsquareutil.la -lpthread

small_fulcrum_progression_5_SOURCES = small-fulcrum-progression-5.c
small_fulcrum_progression_5_LDADD = -lm libmagicsquareutil.la -lpthread

fulcrum_progression_5_SOURCES = fulcrum-progression-5.c
fulcrum_progression_5_LDADD = -lm libmagicsquareutil.la -lpthread

small_reverse_fulcrum_progression_1_SOURCES = small-reverse-fulcrum-progression-1.c
small_reverse_fulcrum_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

reverse_fulcrum_progression_1_SOURCES = reverse-fulcrum-progression-1.c
reverse_fulcrum_progression_1_LDADD = -lm libmagicsquareutil.la -lpthread

permute_square_SOURCES = permute-square.c
permute_square_LDADD = -lm libmagicsquareutil.la -lpthread

transform_square_SOURCES = transform-square.c
transform_square_LDADD = -lm libmagicsquareutil.la -lpthread

count_squares_SOURCES = count-squares.c
count_squares_LDADD = -lm libmagicsquareutil.la -lpthread

count_primes_SOURCES = count-primes.c
count_primes_LDADD = -lm libmagicsquareutil.la -lpthread

count_coprimes_SOURCES = count-coprimes.c
count_coprimes_LDADD = -lm libmagicsquareutil.la -lpthread

reduce_square_SOURCES = reduce-square.c
reduce_square_LDADD = -lm libmagicsquareutil.la -lpthread

expand_square_SOURCES = expand-square.c
expand_square_LDADD = -lm libmagicsquareutil.la -lpthread

rotate_square_SOURCES = rotate-square.c
rotate_square_LDADD = -lm libmagicsquareutil.la -lpthread

type_square_SOURCES = type-square.c
type_square_LDADD = -lm libmagicsquareutil.la -lpthread

gcd_square_SOURCES = gcd-square.c
gcd_square_LDADD = -lm libmagicsquareutil.la -lpthread

filter_perfect_square_SOURCES = filter-perfect-square.c
filter_perfect_square_LDADD = -lm libmagicsquareutil.la -lpthread

sort_square_SOURCES = sort-square.c
sort_square_LDADD = -lm libmagicsquareutil.la -lpthread

number_square_SOURCES = number-square.c
number_square_LDADD = -lm libmagicsquareutil.la -lpthread

check_square_SOURCES = check-square.c
check_square_LDADD = -lm libmagicsquareutil.la -lpthread

progression_type_square_SOURCES = progression-type-square.c
progression_type_square_LDADD = -lm libmagicsquareutil.la -lpthread

structure_square_SOURCES = structure-square.c
structure_square_LDADD = -lm libmagicsquareutil.la -lpthread

gen_six_sq_SOURCES = gen-six-sq.c
gen_six_sq_LDADD = -lm libmagicsquareutil.la -lpthread

gen_six_sq_small_SOURCES = gen-six-sq-small.c
gen_six_sq_small_LDADD = -lm libmagicsquareutil.la -lpthread

mn_expand_SOURCES = mn-expand.c
mn_expand_LDADD = -lm libmagicsquareutil.la -lpthread

display_square_SOURCES = display-square.c
display_square_LDADD = -lm libmagicsquareutil.la -lpthread

sq_seq_SOURCES = sq-seq.c
sq_seq_LDADD = -lm

find_2sq_progressions_SOURCES = find-2sq-progressions.c
find_2sq_progressions_LDADD = -lm

find_2sq_progressions_sq_SOURCES = find-2sq-progressions-sq.c
find_2sq_progressions_sq_LDADD = -lm libmagicsquareutil.la -lpthread

seq_mul_SOURCES = seq-mul.c
seq_mul_LDADD = -lm libmagicsquareutil.la -lpthread

4sq_SOURCES = 4sq.c
4sq_LDADD = -lm libmagicsquareutil.la -lpthread

gen_progression_SOURCES = gen-progression.c
gen_progression_LDADD = -lm libmagicsquareutil.la -lpthread

complete_4sq_progression_SOURCES = complete-4sq-progression.c
complete_4sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

convert_binary_gmp_records_to_text_SOURCES = convert-binary-gmp-records-to-text.c
convert_binary_gmp_records_to_text_LDADD = -lm libmagicsquareutil.la -lpthread

morgenstern_five_type_SOURCES = morgenstern-five-type.c
morgenstern_five_type_LDADD = -lm libmagicsquareutil.la -lpthread

mn_seq_small_SOURCES = mn-seq-small.c
mn_seq_small_LDADD= -lm

mn_seq_SOURCES = mn-seq.c
mn_seq_LDADD= -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_1_SOURCES = small-morgenstern-search-type-1.c
small_morgenstern_search_type_1_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_2_SOURCES = small-morgenstern-search-type-2.c
small_morgenstern_search_type_2_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_3_SOURCES = small-morgenstern-search-type-3.c
small_morgenstern_search_type_3_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_4_SOURCES = small-morgenstern-search-type-4.c
small_morgenstern_search_type_4_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_5_SOURCES = small-morgenstern-search-type-5.c
small_morgenstern_search_type_5_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_6_SOURCES = small-morgenstern-search-type-6.c
small_morgenstern_search_type_6_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_7_SOURCES = small-morgenstern-search-type-7.c
small_morgenstern_search_type_7_LDADD = -lm libmagicsquareutil.la -lpthread

small_morgenstern_search_type_8_SOURCES = small-morgenstern-search-type-8.c
small_morgenstern_search_type_8_LDADD = -lm libmagicsquareutil.la -lpthread

mine_3sq_progressions_SOURCES = mine-3sq-progressions.c
mine_3sq_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

mine_progressions_SOURCES = mine-progressions.c
mine_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

mine_near_progressions_SOURCES = mine-near-progressions.c
mine_near_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

mine_2sq_progressions_SOURCES = mine-2sq-progressions.c
mine_2sq_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

mine_coprimes_SOURCES = mine-coprimes.c
mine_coprimes_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_mn_SOURCES = find-3sq-progressions-mn.c
find_3sq_progressions_mn_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_near_progressions_SOURCES = find-3sq-near-progressions.c
find_3sq_near_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_sq_SOURCES = find-3sq-progressions-sq.c
find_3sq_progressions_sq_LDADD = -lm libmagicsquareutil.la -lpthread

find_2sq_progressions_mn_SOURCES = find-2sq-progressions-mn.c
find_2sq_progressions_mn_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_dist_SOURCES = find-3sq-progressions-dist.c
find_3sq_progressions_dist_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_conrad_SOURCES = find-3sq-progressions-conrad.c
find_3sq_progressions_conrad_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_kahn_kwong_SOURCES = find-3sq-progressions-kahn-kwong.c
find_3sq_progressions_kahn_kwong_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_SOURCES = find-3sq-progressions.c
find_3sq_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

small_find_3sq_progressions_gutierrez_SOURCES = small-find-3sq-progressions-gutierrez.c
small_find_3sq_progressions_gutierrez_LDADD = -lm libmagicsquareutil.la -lpthread
small_find_3sq_progressions_sq_SOURCES = small-find-3sq-progressions-sq.c
small_find_3sq_progressions_sq_LDADD = -lm libmagicsquareutil.la -lpthread

find_3sq_progressions_gutierrez_SOURCES = find-3sq-progressions-gutierrez.c
find_3sq_progressions_gutierrez_LDADD = -lm libmagicsquareutil.la -lpthread

complete_3sq_progression_SOURCES = complete-3sq-progression.c
complete_3sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

reduce_3sq_progression_SOURCES = reduce-3sq-progression.c
reduce_3sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

reduce_2sq_progression_SOURCES = reduce-2sq-progression.c
reduce_2sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

filter_coprime_pair_SOURCES = filter-coprime-pair.c
filter_coprime_pair_LDADD = -lm libmagicsquareutil.la -lpthread

lucas_square_SOURCES = lucas-square.c
lucas_square_LDADD = -lm libmagicsquareutil.la -lpthread

libmagicsquareutil_la_SOURCES=magicsquareutil.c magicsquareutil.h \
			      4sq-progressions.c nine-progressions.c \
			      morgenstern.c

liblinecount_la_SOURCES=linecount.c linecount.h

nine_search_SOURCES = nine-search.c
nine_search_LDADD = -lm libmagicsquareutil.la -lpthread

3sq_pair_search_SOURCES = 3sq-pair-search.c
3sq_pair_search_LDADD = -lm libmagicsquareutil.la -lpthread

near_3sq_pair_search_616_SOURCES = near-3sq-pair-search-616.c
near_3sq_pair_search_616_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_61_SOURCES = 3sq-pair-search-61.c
3sq_pair_search_61_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_64_SOURCES = 3sq-pair-search-64.c
3sq_pair_search_64_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_65_SOURCES = 3sq-pair-search-65.c
3sq_pair_search_65_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_search_coords_unfilled_SOURCES = 3sq-search-coords-unfilled.c
3sq_search_coords_unfilled_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_search_coords_SOURCES = 3sq-search-coords.c
3sq_search_coords_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_search_coords_small_SOURCES = 3sq-search-coords-small.c
3sq_search_coords_small_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_67_SOURCES = 3sq-pair-search-67.c
3sq_pair_search_67_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_68_SOURCES = 3sq-pair-search-68.c
3sq_pair_search_68_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_69_SOURCES = 3sq-pair-search-69.c
3sq_pair_search_69_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_610_SOURCES = 3sq-pair-search-610.c
3sq_pair_search_610_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_612_SOURCES = 3sq-pair-search-612.c
3sq_pair_search_612_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_615_SOURCES = 3sq-pair-search-615.c
3sq_pair_search_615_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_615b_SOURCES = 3sq-pair-search-615b.c
3sq_pair_search_615b_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_search_615_SOURCES = 3sq-search-615.c
3sq_search_615_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

3sq_pair_search_616_SOURCES = 3sq-pair-search-616.c
3sq_pair_search_616_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

2sq_search_63_SOURCES = 2sq-search-63.c
2sq_search_63_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

2sq_search_63_small_SOURCES = 2sq-search-63-small.c
2sq_search_63_small_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

close_seven_square_SOURCES = close-seven-square.c
close_seven_square_LDADD = -lm libmagicsquareutil.la liblinecount.la -lpthread

odd_square_SOURCES = odd-square.c
odd_square_LDADD = -lm libmagicsquareutil.la -lpthread

siamese_square_SOURCES = siamese-square.c
siamese_square_LDADD = -lm libmagicsquareutil.la -lpthread

gutierrez_square_SOURCES = gutierrez-square.c
gutierrez_square_LDADD = -lm libmagicsquareutil.la -lpthread

check_divisors_SOURCES = check-divisors.c
check_divisors_LDADD = -lm libmagicsquareutil.la -lpthread

hillyer_square_SOURCES = hillyer-square.c
hillyer_square_LDADD = -lm libmagicsquareutil.la -lpthread

multiply_3sq_progression_SOURCES = multiply-3sq-progression.c
multiply_3sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

scissor_square_SOURCES = scissor-square.c
scissor_square_LDADD = -lm libmagicsquareutil.la -lpthread

unique_squares_SOURCES = unique-squares.c
unique_squares_LDADD = -lm libmagicsquareutil.la -lpthread

split_gmp_SOURCES = split-gmp.c
split_gmp_LDADD = -lm libmagicsquareutil.la -lpthread

sort_gmp_SOURCES = sort-gmp.c
sort_gmp_LDADD = -lm libmagicsquareutil.la -lpthread

merge_gmp_SOURCES = merge-gmp.c
merge_gmp_LDADD = -lm libmagicsquareutil.la -lpthread

mod_square_SOURCES = mod-square.c
mod_square_LDADD = -lm libmagicsquareutil.la -lpthread

combination_square_SOURCES = combination-square.c
combination_square_LDADD = -lm libmagicsquareutil.la -lpthread

walk_3sq_progression_SOURCES = walk-3sq-progression.c
walk_3sq_progression_LDADD = -lm libmagicsquareutil.la -lpthread

morgenstern_search_mnpr_SOURCES = morgenstern-search-mnpr.c
morgenstern_search_mnpr_LDADD = -lm libmagicsquareutil.la -lpthread

generate_mnpr_SOURCES = generate-mnpr.c
generate_mnpr_LDADD = -lm libmagicsquareutil.la -lpthread

find_squares_for_sum_SOURCES = find-squares-for-sum.c
find_squares_for_sum_LDADD = -lm libmagicsquareutil.la -lpthread

morgenstern_search_SOURCES = morgenstern-search.c
morgenstern_search_LDADD = -lm libmagicsquareutil.la -lpthread

fill_square_SOURCES = fill-square.c
fill_square_LDADD = -lm libmagicsquareutil.la -lpthread

no_two_same_SOURCES = no-two-same.c
no_two_same_LDADD = -lm libmagicsquareutil.la -lpthread

gen_middle_squares_SOURCES = gen-middles.c avl.c avl.h middle-numbers.c
gen_middle_squares_LDADD = -lm libmagicsquareutil.la -lpthread

gen_diag_unfilled_square_SOURCES = gen-diag-unfilled-square.c
gen_diag_unfilled_square_LDADD = -lm libmagicsquareutil.la -lpthread

3sq_search_61_small_SOURCES = 3sq-search-61-small.c
3sq_search_61_small_LDADD = -lm libmagicsquareutil.la -lpthread

cycle_square_63_SOURCES = cycle-square-63.c
cycle_square_63_LDADD = -lm libmagicsquareutil.la -lpthread

zerocen_SOURCES = zerocen.c
zerocen_LDADD = -lm -lpthread

search_62_SOURCES = search-62.c
search_62_LDADD = -lm libmagicsquareutil.la -lpthread

search_62_small_SOURCES = search-62-small.c
search_62_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_63_small_SOURCES = search-63-small.c
search_63_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_63_SOURCES = search-63.c
search_63_LDADD = -lm libmagicsquareutil.la -lpthread

search_64_SOURCES = search-64.c
search_64_LDADD = -lm libmagicsquareutil.la -lpthread

search_64_small_SOURCES = search-64-small.c
search_64_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_65_SOURCES = search-65.c
search_65_LDADD = -lm libmagicsquareutil.la -lpthread

search_65_small_SOURCES = search-65-small.c
search_65_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_614_SOURCES = search-614.c
search_614_LDADD = -lm libmagicsquareutil.la -lpthread

search_614_small_SOURCES = search-614-small.c
search_614_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_615_SOURCES = search-615.c
search_615_LDADD = -lm libmagicsquareutil.la -lpthread

search_615_small_SOURCES = search-615-small.c
search_615_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_616_SOURCES = search-616.c
search_616_LDADD = -lm libmagicsquareutil.la -lpthread

search_61_SOURCES = search-61.c
search_61_LDADD = -lm libmagicsquareutil.la -lpthread

search_66_SOURCES = search-66.c
search_66_LDADD = -lm libmagicsquareutil.la -lpthread

search_66_small_SOURCES = search-66-small.c
search_66_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_67_SOURCES = search-67.c
search_67_LDADD = -lm libmagicsquareutil.la -lpthread

search_67_small_SOURCES = search-67-small.c
search_67_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_68_SOURCES = search-68.c
search_68_LDADD = -lm libmagicsquareutil.la -lpthread

search_68_small_SOURCES = search-68-small.c
search_68_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_69_SOURCES = search-69.c
search_69_LDADD = -lm libmagicsquareutil.la -lpthread

search_69_small_SOURCES = search-69-small.c
search_69_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_610_SOURCES = search-610.c
search_610_LDADD = -lm libmagicsquareutil.la -lpthread

search_610_small_SOURCES = search-610-small.c
search_610_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_611_SOURCES = search-611.c
search_611_LDADD = -lm libmagicsquareutil.la -lpthread

search_611_small_SOURCES = search-611-small.c
search_611_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_612_SOURCES = search-612.c
search_612_LDADD = -lm libmagicsquareutil.la -lpthread

search_612_small_SOURCES = search-612-small.c
search_612_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_613_SOURCES = search-613.c
search_613_LDADD = -lm libmagicsquareutil.la -lpthread

search_613_small_SOURCES = search-613-small.c
search_613_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_61_small_SOURCES = search-61-small.c
search_61_small_LDADD = -lm libmagicsquareutil.la -lpthread

search_616_small_SOURCES = search-616-small.c
search_616_small_LDADD = -lm libmagicsquareutil.la -lpthread

gen_63_center_SOURCES = gen-63-center.c prime-numbers.c known-63-centers.c
gen_63_center_LDADD = -lm libmagicsquareutil.la -lpthread


gen_63_center_small_SOURCES = gen-63-center-small.c prime-numbers.c known-63-centers.c
gen_63_center_small_LDADD = -lm libmagicsquareutil.la -lpthread

count_negatives_SOURCES = count-negatives.c
count_negatives_LDADD = -lm libmagicsquareutil.la -lpthread

sq_seq_finder_SOURCES = sq-seq-finder.c
sq_seq_finder_LDADD = -lm libmagicsquareutil.la -lpthread

small_sq_seq_finder_SOURCES = small-sq-seq-finder.c
small_sq_seq_finder_LDADD = -lm libmagicsquareutil.la -lpthread

count_unique_factors_SOURCES = count-unique-factors.c
count_unique_factors_LDADD = -lm libmagicsquareutil.la -lpthread

filter_prime_SOURCES = filter-prime.c
filter_prime_LDADD = -lm libmagicsquareutil.la -lpthread

search_progressions_SOURCES = search-progressions.c
search_progressions_LDADD = -lm libmagicsquareutil.la -lpthread

search_progressions_small_SOURCES = search-progressions-small.c
search_progressions_small_LDADD = -lm libmagicsquareutil.la -lpthread

EXTRA_DIST = auto-transform-square uniq-squares parallel-merge-gmp
