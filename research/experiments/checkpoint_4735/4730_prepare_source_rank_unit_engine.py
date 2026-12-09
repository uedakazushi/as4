from pathlib import Path
p=Path('work/4177_exact_column_content.cpp').read_text();cut=p.index('std::ofstream contents');p=p[:cut]+r'''
 std::ofstream operations(std::string(argv[2])+"_operations.txt");const char*names[3]={"s","q","u"};
 auto logpoly=[&](const char*kind,uint64_t key,const Pol&h){char*ss=fmpz_mpoly_get_str_pretty(h.p,names,CTX);operations<<kind<<"\t"<<key<<"\t"<<ss<<"\n";flint_free(ss);};
 // Targets are deliberately excluded. No vacuous nt=0 target-stop condition.
 for(uint32_t j=ns;j<cols.size();j++){for(auto&[r,a]:*cols[j])rows[r].erase(j);cols[j].reset();}cols.resize(ns);keys.resize(ns);nt=0;
 size_t rownorms=0,colnorms=0;
 auto normalize_column=[&](uint32_t j){if(cols[j]->empty())return;Pol h=column_content(*cols[j]);if(!one(h)){logpoly("COL",keys[j],h);for(auto&[r,a]:*cols[j])a=divexact(a,h);colnorms++;}};
 for(uint32_t r=0;r<rows.size();r++){Pol h;bool first=true;std::vector<uint32_t>order(rows[r].begin(),rows[r].end());std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return fmpz_mpoly_length(cols[a]->at(r).p,CTX)<fmpz_mpoly_length(cols[b]->at(r).p,CTX);});for(auto j:order){if(first){h=cols[j]->at(r);first=false;}else h=gcdp(h,cols[j]->at(r));if(one(h))break;}if(!first&&!one(h)){logpoly("ROW",vkeys[r],h);for(auto j:order)cols[j]->at(r)=divexact(cols[j]->at(r),h);rownorms++;}}
 for(uint32_t j=0;j<ns;j++)normalize_column(j);
 std::cout<<"SOURCE_ONLY_ROW_COLUMN_CONTENTS_READY "<<rownorms<<" "<<colnorms<<" seconds "<<seconds()<<std::endl;
 auto termcount=[&](){uint64_t n=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)n+=fmpz_mpoly_length(a.p,CTX);return n;};uint64_t initialterms=termcount();std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="NO_MONOMIAL_UNIT_PIVOT_INCONCLUSIVE";
 while(seconds()<budget){
  bool found=false;std::tuple<uint64_t,uint64_t,uint32_t,uint64_t>best;uint32_t pc=0,pr=0;
  for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){
   uint64_t ct=0;for(auto&[r,a]:*cols[j])ct+=fmpz_mpoly_length(a.p,CTX);
   for(auto&[r,a]:*cols[j])if(fmpz_mpoly_length(a.p,CTX)==1){uint64_t cost=(rows[r].size()-1)*(cols[j]->size()-1);auto score=std::make_tuple(cost,ct,keys[j],vkeys[r]);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  }
  if(!found)break;Col&pivot=*cols[pc];Pol p=pivot.at(pr);logpoly("PIVOT",vkeys[pr],p);operations<<"SOURCE\t"<<keys[pc]<<"\n";std::vector<uint32_t>affected(rows[pr].begin(),rows[pr].end());std::sort(affected.begin(),affected.end());
  for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),g=gcdp(p,a),p1=divexact(p,g),a1=divexact(a,g);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
   if(c.count(pr))throw std::runtime_error("source pivot row survived");normalize_column(j);
  }
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();uint32_t active=0;for(auto&c:cols)if(c&&!c->empty())active++;uint64_t terms=termcount();std::cout<<"EXACT_SOURCE_UNIT_RANK_PIVOT "<<pivots.size()<<" active "<<active<<" terms "<<terms<<" cost "<<std::get<0>(best)<<" seconds "<<seconds()<<std::endl;
  if(!active){reason="ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK";break;}
  if(terms>initialterms+initialterms/4){reason="TERM_GROWTH_LIMIT_INCONCLUSIVE";break;}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 if(seconds()>=budget&&reason!="ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK")reason="TIME_BUDGET_INCONCLUSIVE";
 operations.close();uint32_t active=0;for(auto&c:cols)if(c&&!c->empty())active++;
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");for(auto [key,row]:pivots)seq<<key<<" "<<row<<"\n";seq.close();
 bool saved=false;uint64_t bytes=0;std::string statepath=std::string(argv[2])+"_state.bin";
 if(active){std::ofstream state(statepath,std::ios::binary);auto raw=[&](const char*p,size_t n){bytes+=n;if(bytes>350000000)throw std::runtime_error("output state byte budget exceeded; partial new state only");state.write(p,n);if(!state)throw std::runtime_error("state write failed");};auto w32=[&](uint32_t v){raw((char*)&v,4);};auto w64=[&](uint64_t v){raw((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(0);
  for(uint32_t j=0;j<cols.size();j++)if(cols[j]&&!cols[j]->empty()){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(a.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("source state exponent overflow");w32(e[0]|(e[1]<<8)|(e[2]<<16));fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());raw(coeff.data(),coeff.size());}}}state.close();saved=true;
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\""<<reason<<"\",\"initial_sources\":"<<ns<<",\"new_exact_monomial_pivots\":"<<pivots.size()<<",\"nonzero_residual_source_columns\":"<<active<<",\"source_rows_normalized\":"<<rownorms<<",\"source_column_normalizations\":"<<colnorms<<",\"initial_terms\":"<<initialterms<<",\"remaining_terms\":"<<termcount()<<",\"state_saved\":"<<(saved?"true":"false")<<",\"state_bytes\":"<<bytes<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<reason<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
''';Path('work/4730_source_rank_unit_engine.cpp').write_text(p)
