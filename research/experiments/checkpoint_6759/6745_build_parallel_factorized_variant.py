from pathlib import Path
h=Path('work/6709_factorized_known_unit_arithmetic.hpp').read_text()
h=h.replace('static std::map<std::pair<size_t,uint64_t>,Pol> power_cache;','static thread_local std::map<std::pair<size_t,uint64_t>,Pol> power_cache;').replace('static std::array<std::vector<uint64_t>,7> filter_k_powers,filter_tau_powers;','static thread_local std::array<std::vector<uint64_t>,7> filter_k_powers,filter_tau_powers;').replace('static uint64_t filter_nondivision_shortcuts=0,filter_exact_division_attempts=0;','static thread_local uint64_t filter_nondivision_shortcuts=0,filter_exact_division_attempts=0;')
Path('work/6745_thread_local_factorized_arithmetic.hpp').write_text(h)
p=Path('work/6737_target_lookahead_known_unit_prefix.cpp').read_text().replace('#include "6709_factorized_known_unit_arithmetic.hpp"','#include "6745_thread_local_factorized_arithmetic.hpp"\n#include <omp.h>')
a=p.index('  for(uint32_t j:affected)');b=p.index('\n  for(auto&[r,a]:pivot)',a)
new=r'''  std::vector<std::vector<uint32_t>>added(affected.size()),removed(affected.size());std::vector<std::string>errors(affected.size());
  uint64_t before_shortcuts=filter_nondivision_shortcuts,before_attempts=filter_exact_division_attempts,total_shortcuts=0,total_attempts=0;
#pragma omp parallel num_threads(4) reduction(+:total_shortcuts,total_attempts)
  {
   uint64_t local_shortcuts=filter_nondivision_shortcuts,local_attempts=filter_exact_division_attempts;
#pragma omp for schedule(dynamic,1)
   for(size_t index=0;index<affected.size();index++){
    uint32_t j=affected[index];if(j==pc)continue;
    try{
     FCol&c=*cols[j];RatUnit multiplier=divide_by_known_unit(c.at(pr),p);
     for(auto&[r,value]:pivot){RatUnit term=multiply(multiplier,value);auto it=c.find(r);if(it==c.end()){if(nonzero(term)){c.emplace(r,negate(term));added[index].push_back(r);}}else{RatUnit next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else{c.erase(it);removed[index].push_back(r);}}}
     if(c.count(pr))throw std::runtime_error("parallel exact pivot row failed to cancel");
    }catch(const std::exception&e){errors[index]=e.what();}
   }
   total_shortcuts+=filter_nondivision_shortcuts-local_shortcuts;total_attempts+=filter_exact_division_attempts-local_attempts;
  }
  filter_nondivision_shortcuts=before_shortcuts+total_shortcuts;filter_exact_division_attempts=before_attempts+total_attempts;
  for(size_t index=0;index<affected.size();index++){
   if(!errors[index].empty())throw std::runtime_error(errors[index]);uint32_t j=affected[index];
   for(uint32_t r:added[index])rows[r].insert(j);for(uint32_t r:removed[index])rows[r].erase(j);
  }'''
p=p[:a]+new+p[b:]
p=p.replace('PASS_EXACT_TARGET_LOOKAHEAD_KNOWN_UNIT_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_PARALLEL_TARGET_LOOKAHEAD_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6746_parallel_target_lookahead_prefix.cpp').write_text(p)
