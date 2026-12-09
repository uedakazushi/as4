from pathlib import Path
s=Path('work/7288_polynomial_source_shift_noop_guard_R15_batch_prefix.cpp').read_text().replace('#include "7278_polynomial_source_shift_completion.hpp"','#include "7278_polynomial_source_shift_completion.hpp"\n#include "7300_polynomial_division_source_completion.hpp"')
needle='if(!w.found)continue;\n   FCol combined;'
replace='''if(!w.found){std::vector<std::tuple<slong,uint32_t>>choices;for(auto j:rows[r])if(j<ns&&cols[j]&&cols[j]->count(r)){auto nn=fmpz_mpoly_length(cols[j]->at(r).n.p,CTX);if(nn<=4096)choices.emplace_back(nn,j);}std::sort(choices.begin(),choices.end());std::vector<RowEntry>large,used;for(auto[nn,j]:choices){bool same=false;for(auto&e:large)if(fmpz_mpoly_equal(e.value.n.p,cols[j]->at(r).n.p,CTX)){same=true;break;}if(!same){large.push_back(RowEntry{keys[j],cols[j]->at(r)});if(large.size()>=16)break;}}auto divided=bounded_polynomial_division_completion(wentries,large,used);if(divided.found){wentries=std::move(used);w=std::move(divided);std::cout<<"POLYNOMIAL_DIVISION_UNITIZER_FOUND row "<<wordkeys[r]<<" source_weights "<<w.nonzero_weights<<" seconds "<<elapsed()<<std::endl;}}if(!w.found)continue;
   FCol combined;'''
assert needle in s;s=s.replace(needle,replace)
needle='if(!found){std::cout<<"AUTO_UNITIZER_NOT_FOUND_IN_BOUNDED_POOLS'
replace='''{std::ofstream d(std::string(argv[2])+"_division_search_diagnostics.json");d<<"{\\\"rows_tested\\\":"<<division_rows<<",\\\"full_small_pool_nonunit_gcd_rows\\\":"<<division_pool_common_nonunit<<",\\\"successive_integer_polynomial_divisions\\\":"<<division_trials<<",\\\"known_unit_remainders_found\\\":"<<division_hits<<",\\\"small_divisors_per_row_limit\\\":4,\\\"distinct_numerator_candidates_per_row_limit\\\":16,\\\"candidate_numerator_term_limit\\\":4096,\\\"no_unknown_factor_inverted\\\":true,\\\"no_exhaustion_claim\\\":true}\\n";}
  if(!found){std::cout<<"AUTO_UNITIZER_NOT_FOUND_IN_BOUNDED_POOLS'''
assert needle in s;s=s.replace(needle,replace)
Path('work/7300_polynomial_division_R15_batch_prefix.cpp').write_text(s);print('POLYNOMIAL_DIVISION_ENGINE_BUILT_UNTESTED')
