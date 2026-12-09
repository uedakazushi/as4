from pathlib import Path
p=Path('work/6746_parallel_target_lookahead_prefix.cpp').read_text()
helper=Path('work/6729_score_actual_row_unitizers.cpp').read_text();helper=helper[helper.index('bool independent_cleared_sum_is_zero'):helper.index('int main(')]
p=p.replace('int main(',helper+'int main(',1)
needle=' std::ifstream sequence;'
insert=r''' bool unitizer_pending=false;uint32_t unitizer_pc=0,unitizer_pr=0;
 if(argc>6){
  if(prescribed)throw std::runtime_error("unitizer completion cannot combine with prescribed prefix");
  std::ifstream weights(argv[6]);uint32_t count,n,monomial;uint64_t word;weights>>count>>word>>monomial>>n;if(!weights||count!=1||!rowid.count(word))throw std::runtime_error("unitizer expects exactly one actual word-row witness");
  struct Weight{uint32_t key,j;RatUnit alpha;};std::vector<Weight>ws;FCol combined;uint64_t largest=0;
  for(uint32_t i=0;i<n;i++){
   Weight w;std::string qq;weights>>w.key>>qq;for(auto&e:w.alpha.e)weights>>e;fmpz_mpoly_one(w.alpha.n.p,CTX);
   if(!weights||fmpq_set_str(w.alpha.q,qq.c_str(),10)||!known_unit(w.alpha)||!sourcepos.count(w.key))throw std::runtime_error("invalid known-unit source coefficient");fmpq_canonicalise(w.alpha.q);w.j=sourcepos.at(w.key);if(!cols[w.j]||cols[w.j]->empty())throw std::runtime_error("unitizer source disappeared");
   uint64_t mass=0;for(auto&[r,a]:*cols[w.j]){mass+=fmpz_mpoly_length(a.n.p,CTX);RatUnit term=multiply(w.alpha,a);auto it=combined.find(r);if(it==combined.end()){if(nonzero(term))combined.emplace(r,std::move(term));}else{RatUnit sum=add_or_subtract(it->second,term,false);if(nonzero(sum))it->second=std::move(sum);else combined.erase(it);}}
   if(mass>=largest){largest=mass;unitizer_pc=w.j;}ws.push_back(std::move(w));
  }
  std::string extra;if(weights>>extra)throw std::runtime_error("extra unitizer weight data");unitizer_pr=rowid.at(word);Pol wanted;fmpz_t one;fmpz_init(one);fmpz_one(one);ulong ex[3]={monomial&255,monomial>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(wanted.p,one,ex,CTX);fmpz_clear(one);
  if(!combined.count(unitizer_pr)||!same_canonical(combined.at(unitizer_pr),from_polynomial(wanted))||!known_unit(combined.at(unitizer_pr)))throw std::runtime_error("actual source combination does not make claimed known unit");
  std::set<uint32_t>unionrows;for(auto&w:ws)for(auto&[r,a]:*cols[w.j])unionrows.insert(r);for(auto&[r,a]:combined)unionrows.insert(r);
  for(uint32_t r:unionrows){std::vector<RatUnit>identity;if(combined.count(r))identity.push_back(combined.at(r));for(auto&w:ws){auto it=cols[w.j]->find(r);if(it!=cols[w.j]->end()){RatUnit term=it->second;fmpq_mul(term.q,term.q,w.alpha.q);fmpq_neg(term.q,term.q);for(size_t i=0;i<9;i++)term.e[i]+=w.alpha.e[i];identity.push_back(std::move(term));}}if(!independent_cleared_sum_is_zero(identity))throw std::runtime_error("unitizer actual full column integer identity fails");}
  bool negative=false;for(auto&[r,a]:combined)if(r!=unitizer_pr){std::vector<RatUnit>identity{a,rational_constant("1")};for(auto&w:ws){auto it=cols[w.j]->find(r);if(it!=cols[w.j]->end())identity.push_back(negate(multiply(w.alpha,it->second)));}if(independent_cleared_sum_is_zero(identity))throw std::runtime_error("unitizer nonpivot plusone not rejected");negative=true;break;}if(!negative)throw std::runtime_error("unitizer needs actual nonpivot row for negative control");
  bool determinant_unit=false;for(auto&w:ws)if(w.j==unitizer_pc){if(determinant_unit)throw std::runtime_error("duplicate destination weight");determinant_unit=known_unit(w.alpha);}if(!determinant_unit)throw std::runtime_error("replacement determinant not known unit");
  for(auto&[r,a]:*cols[unitizer_pc])rows[r].erase(unitizer_pc);for(auto&[r,a]:combined)rows[r].insert(unitizer_pc);cols[unitizer_pc]=std::make_unique<FCol>(std::move(combined));unitizer_pending=true;
  std::ofstream witness(std::string(argv[2])+"_unitizer_applied.json");witness<<"{\"status\":\"PASS_ACTUAL_SOURCE_COLUMN_KNOWN_UNIT_DETERMINANT_COMPLETION\",\"weight_file\":\""<<argv[6]<<"\",\"word_row\":"<<word<<",\"source_weights\":"<<n<<",\"destination_key\":"<<keys[unitizer_pc]<<",\"all_column_rows_independent_ZZ_verified\":"<<unionrows.size()<<",\"actual_nonpivot_plus_one_rejected\":true,\"source_span_preserved_by_known_unit_determinant\":true,\"targets_unchanged_before_pivot\":true,\"seconds\":"<<elapsed()<<"}\n";
  std::cout<<"APPLIED_EXACT_SOURCE_COLUMN_UNITIZER weights "<<n<<" destination "<<keys[unitizer_pc]<<" row "<<word<<" all_word_rows_ZZ_checked "<<unionrows.size()<<" seconds "<<elapsed()<<std::endl;
 }
'''
p=p.replace(needle,insert+needle,1)
p=p.replace('  if(prescribed){uint32_t key;','  if(unitizer_pending){pc=unitizer_pc;pr=unitizer_pr;found=true;unitizer_pending=false;}else if(prescribed){uint32_t key;',1)
p=p.replace('PASS_EXACT_PARALLEL_TARGET_LOOKAHEAD_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_UNITIZER_COMPLETED_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6756_unitizer_completion_known_unit_prefix.cpp').write_text(p)
