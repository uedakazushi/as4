from pathlib import Path
h=Path('work/6725_exact_row_monomial_span.hpp').read_text().replace('"6709_factorized_known_unit_arithmetic.hpp"','"6745_thread_local_factorized_arithmetic.hpp"')
Path('work/6763_thread_local_QQ_row_span.hpp').write_text(h)
p=Path('work/6761_gzip_unitizer_completion_prefix.cpp').read_text().replace('#include "6745_thread_local_factorized_arithmetic.hpp"','#include "6763_thread_local_QQ_row_span.hpp"')
p=p.replace('bool unitizer_pending=false;uint32_t unitizer_pc=0,unitizer_pr=0;','bool unitizer_pending=false;uint32_t unitizer_pc=0,unitizer_pr=0;size_t completion_count=0,current_pivot_count=0;')
p=p.replace(' if(argc>6){\n  if(prescribed)', ' auto apply_unitizer_file=[&](const std::string&file){\n  if(prescribed)',1)
p=p.replace('std::ifstream weights(argv[6]);','std::ifstream weights(file);',1)
p=p.replace('"_unitizer_applied.json"','"_unitizer_"+std::to_string(completion_count)+"_applied.json"',1)
p=p.replace('<<argv[6]<<','<<file<<',1)
p=p.replace('witness<<"{\\"status\\"','witness<<"{\\"before_completed_pivots\\":"<<current_pivot_count<<",\\"completion_event_index\\":"<<completion_count<<",\\"status\\"',1)
p=p.replace('\n }\n std::ifstream sequence;','\n  completion_count++;\n };if(argc>6&&std::string(argv[6])!="-")apply_unitizer_file(argv[6]);\n std::ifstream sequence;',1)
insert=r''' size_t initial_global_terms=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)initial_global_terms+=fmpz_mpoly_length(a.n.p,CTX);
 bool automatic_completion=argc>7&&std::string(argv[7])=="auto";
 auto try_auto_unitizer=[&]()->bool{
  auto search_start=elapsed();std::vector<std::vector<RowEntry>>pools(rows.size());std::vector<uint64_t>cm(cols.size(),0),rm(rows.size(),0);
  for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){
   size_t nn=fmpz_mpoly_length(a.n.p,CTX);cm[j]+=nn;rm[r]+=nn;if(j>=ns||nn>64)continue;if(known_unit(a))throw std::runtime_error("auto completion invoked with existing unit pivot");
   auto&pool=pools[r];bool duplicate=false;for(auto&b:pool)if(fmpz_mpoly_equal(a.n.p,b.value.n.p,CTX)){duplicate=true;break;}if(duplicate)continue;
   if(pool.size()>=32&&std::make_pair(nn,keys[j])>=std::make_pair(size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key))continue;
   RowEntry entry;entry.key=keys[j];entry.value=a;pool.push_back(std::move(entry));std::sort(pool.begin(),pool.end(),[](const RowEntry&a,const RowEntry&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);});if(pool.size()>32)pool.pop_back();
  }
  std::vector<std::tuple<int64_t,size_t,uint64_t,uint64_t,uint32_t>>order;
  for(uint32_t r=0;r<pools.size();r++)if(pools[r].size()>1){auto monos=numerator_monomials(pools[r]);if(monos.size()<=512)order.emplace_back(int64_t(monos.size())-int64_t(pools[r].size()),monos.size(),rm[r],wordkeys[r],r);}
  std::sort(order.begin(),order.end());bool found=false;RowMonomialWitness best_witness;std::vector<RowEntry>best_entries;uint32_t best_row=0;std::tuple<size_t,uint64_t,size_t,uint64_t>best_rank;size_t tried=0,candidates=0;
  for(auto&item:order){
   if(elapsed()>=budget||elapsed()-search_start>20){if(!found)stop="TIME_LIMIT_DURING_AUTO_UNITIZER_SEARCH";break;}
   uint32_t r=std::get<4>(item);auto&wentries=pools[r];auto w=exact_row_monomial_span(wentries);tried++;if(!w.found)continue;
   FCol combined;uint32_t dest=0;uint64_t largest=0;
   for(size_t i=0;i<wentries.size();i++)if(nonzero(w.source_weights[i])){
    uint32_t j=sourcepos.at(wentries[i].key);if(cm[j]>=largest){largest=cm[j];dest=j;}
    for(auto&[rr,a]:*cols[j]){RatUnit term=multiply(w.source_weights[i],a);auto it=combined.find(rr);if(it==combined.end()){if(nonzero(term))combined.emplace(rr,std::move(term));}else{RatUnit sum=add_or_subtract(it->second,term,false);if(nonzero(sum))it->second=std::move(sum);else combined.erase(it);}}
   }
   if(!combined.count(r)||!known_unit(combined.at(r)))throw std::runtime_error("candidate did not produce actual known unit");
   uint64_t combined_mass=0;for(auto&[rr,a]:combined)combined_mass+=fmpz_mpoly_length(a.n.p,CTX);uint64_t row_mass=rm[r]-fmpz_mpoly_length(cols[dest]->at(r).n.p,CTX)+1;uint64_t cost=(combined_mass-1)*(row_mass-1);size_t target_terms=0;
   for(uint32_t t=ns;t<cols.size();t++){
    FCol trial=*cols[t];auto hit=trial.find(r);if(hit!=trial.end()){RatUnit mult=divide_by_known_unit(hit->second,combined.at(r));for(auto&[rr,a]:combined){RatUnit term=multiply(mult,a);auto it=trial.find(rr);if(it==trial.end()){if(nonzero(term))trial.emplace(rr,negate(term));}else{RatUnit next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else trial.erase(it);}}if(trial.count(r))throw std::runtime_error("unitizer target lookahead row failed cancellation");}
    for(auto&[rr,a]:trial)target_terms+=fmpz_mpoly_length(a.n.p,CTX);
   }
   auto rank=std::make_tuple(target_terms,cost,w.nonzero_weights,wordkeys[r]);if(!found||rank<best_rank){found=true;best_rank=rank;best_row=r;best_entries=wentries;best_witness=std::move(w);}candidates++;if(candidates>=4)break;
  }
  if(!found){std::cout<<"AUTO_UNITIZER_NOT_FOUND_IN_BOUNDED_POOLS rows_tried "<<tried<<" seconds "<<elapsed()<<std::endl;return false;}
  std::string name=std::string(argv[2])+"_auto_unitizer_"+std::to_string(completion_count);std::ofstream weights(name+"_weights.txt");weights<<1<<"\n"<<wordkeys[best_row]<<" "<<best_witness.monomial<<" "<<best_witness.nonzero_weights<<"\n";
  for(size_t i=0;i<best_entries.size();i++)if(nonzero(best_witness.source_weights[i])){weights<<best_entries[i].key<<" "<<unit_qq_string(best_witness.source_weights[i]);for(auto e:best_witness.source_weights[i].e)weights<<" "<<e;weights<<"\n";}weights.close();if(!weights)throw std::runtime_error("auto unitizer weight output failure");
  std::ofstream row_witness(name+"_row_witness.json");row_witness<<"{\"before_completed_pivots\":"<<current_pivot_count<<",\"candidates_scored\":"<<candidates<<",\"QQ_rows_tried\":"<<tried<<",\"target_terms_if_pivoted\":"<<std::get<0>(best_rank)<<",\"estimated_fill_cost\":"<<std::get<1>(best_rank)<<",\"witness\":"<<row_witness_json(wordkeys[best_row],best_entries,best_witness)<<"}\n";
  apply_unitizer_file(name+"_weights.txt");return true;
 };
'''
p=p.replace(' while(elapsed()<budget){',insert+' while(elapsed()<budget){\n  current_pivot_count=pivots.size();size_t global_terms=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)global_terms+=fmpz_mpoly_length(a.n.p,CTX);if(global_terms>initial_global_terms+initial_global_terms/2){stop="GLOBAL_NUMERATOR_SIZE_LIMIT_PARTIAL_VALID_PREFIX";break;}',1)
p=p.replace('if(!found){stop="NO_MORE_KNOWN_UNIT_PIVOTS";break;}','if(!found){if(automatic_completion&&try_auto_unitizer())continue;if(stop=="TIME_LIMIT_DURING_AUTO_UNITIZER_SEARCH")break;stop=automatic_completion?"NO_QQ_MONOMIAL_UNITIZER_IN_BOUNDED_POOLS":"NO_MORE_KNOWN_UNIT_PIVOTS";break;}',1)
p=p.replace('<<",\\"unit_factors\\":["','<<",\\"completion_events\\":"<<completion_count<<",\\"unit_factors\\":["',1)
p=p.replace('PASS_EXACT_UNITIZER_COMPLETED_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_AUTOMATIC_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
p=p.replace('if(global_terms>initial_global_terms+initial_global_terms/2){','if(pivots.size()%5==0)std::cout<<"GLOBAL_SAVED_NUMERATOR_TERMS "<<global_terms<<" completed_pivots "<<pivots.size()<<" completion_events "<<completion_count<<" seconds "<<elapsed()<<std::endl;if(global_terms>initial_global_terms+initial_global_terms/2){')
p=p.replace('cols[pc].reset();\n  if(pivots.size()', 'cols[pc].reset();bool targets_zero=true;for(uint32_t t=ns;t<cols.size();t++)targets_zero=targets_zero&&cols[t]->empty();if(targets_zero){stop="ALL_TARGETS_ZERO_EXACT_RESIDUAL";break;}\n  if(pivots.size()',1)
Path('work/6763_automatic_QQ_unitizer_completion_prefix.cpp').write_text(p)
