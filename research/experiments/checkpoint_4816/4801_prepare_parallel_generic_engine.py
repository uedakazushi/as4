from pathlib import Path
s=Path('work/4792_source_generic_rank_engine.cpp').read_text();s=s.replace('#include <flint/fmpz.h>','#include <flint/fmpz.h>\n#include <omp.h>')
start=s.index(' auto normalize_all_rows=[&]()');end=s.index(' };normalize_all_rows();',start)+len(' };normalize_all_rows();')
replacement=''' auto normalize_all_rows=[&](){
 std::vector<std::unique_ptr<Pol>> row_factors(rows.size());
 #pragma omp parallel for schedule(dynamic,1) num_threads(3)
 for(slong rr=0;rr<(slong)rows.size();rr++){uint32_t r=(uint32_t)rr;Pol h;bool first=true;std::vector<uint32_t>order(rows[r].begin(),rows[r].end());std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return fmpz_mpoly_length(cols[a]->at(r).p,CTX)<fmpz_mpoly_length(cols[b]->at(r).p,CTX);});for(auto j:order){if(first){h=cols[j]->at(r);first=false;}else h=gcdp(h,cols[j]->at(r));if(one(h))break;}if(!first&&!one(h)){for(auto j:order)cols[j]->at(r)=divexact(cols[j]->at(r),h);row_factors[r]=std::make_unique<Pol>(std::move(h));}}
 for(uint32_t r=0;r<rows.size();r++)if(row_factors[r]){logpoly("ROW",vkeys[r],*row_factors[r]);rownorms++;}
 std::vector<std::unique_ptr<Pol>> factors(ns);
 #pragma omp parallel for schedule(dynamic,1) num_threads(3)
 for(slong jj=0;jj<(slong)ns;jj++){uint32_t j=(uint32_t)jj;if(cols[j]&&!cols[j]->empty()){Pol h=column_content(*cols[j]);if(!one(h)){for(auto&[r,a]:*cols[j])a=divexact(a,h);factors[j]=std::make_unique<Pol>(std::move(h));}}}
 for(uint32_t j=0;j<ns;j++)if(factors[j]){logpoly("COL",keys[j],*factors[j]);colnorms++;}
 };normalize_all_rows();'''
s=s[:start]+replacement+s[end:]
start=s.index('  for(auto j:affected){');end=s.index('  for(auto&[r,a]:pivot)rows[r].erase(pc);',start)
block=s[start:end];block=block.replace('  for(auto j:affected){','  std::vector<std::unique_ptr<Pol>> pending_factors(ns);\n  #pragma omp parallel for schedule(dynamic,1) num_threads(3)\n  for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];').replace('c.emplace(r,std::move(b));rows[r].insert(j);','c.emplace(r,std::move(b));').replace('c.erase(it);rows[r].erase(j);','c.erase(it);').replace('normalize_column(j);','if(!c.empty()){Pol h=column_content(c);if(!one(h)){for(auto&[r,v]:c)v=divexact(v,h);pending_factors[j]=std::make_unique<Pol>(std::move(h));}}')
block+='''  for(uint32_t j=0;j<ns;j++)if(pending_factors[j]){logpoly("COL",keys[j],*pending_factors[j]);colnorms++;}
  for(auto&rr:rows)rr.clear();for(uint32_t j=0;j<ns;j++)if(cols[j])for(auto&[r,a]:*cols[j])rows[r].insert(j);
'''
s=s[:start]+block+s[end:];Path('work/4801_parallel_source_generic_rank_engine.cpp').write_text(s)
