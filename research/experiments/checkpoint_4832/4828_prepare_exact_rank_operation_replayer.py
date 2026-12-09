from pathlib import Path
s=Path('work/4818_max_support_cached_factor_rank_engine.cpp').read_text();s=s[:s.index(' std::ofstream operations(')];s=s.replace('#include <omp.h>','#include <omp.h>\n#include <sstream>');s=s.replace('double budget=std::stod(argv[3]);','');s+='''
 if(nt)throw std::runtime_error("source replayer requires nt0");
 std::unordered_map<uint32_t,uint32_t> keyids;for(uint32_t j=0;j<ns;j++)keyids[keys[j]]=j;
 const char* names[3]={"x","y","z"};
 auto parsepoly=[&](const std::string&v){Pol a;if(fmpz_mpoly_set_str_pretty(a.p,v.c_str(),names,CTX))throw std::runtime_error("bad operation polynomial");if(!nz(a))throw std::runtime_error("zero operation factor");return a;};
 auto fields=[](const std::string&line){std::vector<std::string>v;std::istringstream in(line);std::string part;while(std::getline(in,part,'\\t'))v.push_back(part);return v;};
 std::ifstream op(argv[2]);if(!op)throw std::runtime_error("cannot open exact operation certificate");std::string line;uint64_t pivots=0,rowdivs=0,coldivs=0,duplicates=0;
 while(std::getline(op,line)){
  if(line.empty())continue;auto a=fields(line);if(a.empty())continue;
  if(a[0]=="ROW"){
   if(a.size()!=3)throw std::runtime_error("bad ROW certificate");uint64_t rk=std::stoull(a[1]);uint32_t r=ids.at(rk);Pol h=parsepoly(a[2]);for(auto j:rows[r])cols[j]->at(r)=divexact(cols[j]->at(r),h);rowdivs++;
  }else if(a[0]=="COL"){
   if(a.size()!=3)throw std::runtime_error("bad COL certificate");uint32_t j=keyids.at(std::stoul(a[1]));if(!cols[j]||cols[j]->empty())throw std::runtime_error("COL references missing source");Pol h=parsepoly(a[2]);for(auto&[r,v]:*cols[j])v=divexact(v,h);coldivs++;
  }else if(a[0]=="PIVOT"){
   if(a.size()!=3)throw std::runtime_error("bad PIVOT certificate");uint32_t pr=ids.at(std::stoull(a[1]));Pol p=parsepoly(a[2]);if(!std::getline(op,line))throw std::runtime_error("missing SOURCE after PIVOT");auto b=fields(line);if(b.size()!=2||b[0]!="SOURCE")throw std::runtime_error("bad SOURCE certificate");uint32_t pc=keyids.at(std::stoul(b[1]));if(!cols[pc]||!cols[pc]->count(pr)||!fmpz_mpoly_equal(cols[pc]->at(pr).p,p.p,CTX))throw std::runtime_error("PIVOT coefficient mismatch");Col&pivot=*cols[pc];std::vector<uint32_t>affected(rows[pr].begin(),rows[pr].end());
   #pragma omp parallel for schedule(dynamic,1) num_threads(3)
   for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc)continue;Col&c=*cols[j];Pol aa=c.at(pr),g=gcdp(p,aa),p1=divexact(p,g),a1=divexact(aa,g);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);for(auto&[r,v]:pivot){Pol vv=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(vv.p,vv.p,CTX);if(nz(vv))c.emplace(r,std::move(vv));}else{fmpz_mpoly_sub(it->second.p,it->second.p,vv.p,CTX);if(!nz(it->second))c.erase(it);}}if(c.count(pr))throw std::runtime_error("certified pivot failed to eliminate row");}
   cols[pc].reset();for(auto&rr:rows)rr.clear();for(uint32_t j=0;j<ns;j++)if(cols[j])for(auto&[r,v]:*cols[j])rows[r].insert(j);pivots++;std::cout<<"EXACT_CERTIFICATE_PIVOT_REPLAY "<<pivots<<" seconds "<<seconds()<<std::endl;
  }else if(a[0]=="DUPLICATE"){
   if(a.size()!=4)throw std::runtime_error("bad DUPLICATE certificate");uint32_t j=keyids.at(std::stoul(a[1])),k=keyids.at(std::stoul(a[2]));int sign=std::stoi(a[3]);if(j==k||(sign!=1&&sign!=-1)||!cols[j]||!cols[k]||cols[j]->empty()||cols[j]->size()!=cols[k]->size())throw std::runtime_error("invalid duplicate references");Pol negative;
   for(auto&[r,v]:*cols[j]){auto it=cols[k]->find(r);if(it==cols[k]->end())throw std::runtime_error("duplicate row support mismatch");if(sign==1){if(!fmpz_mpoly_equal(v.p,it->second.p,CTX))throw std::runtime_error("false positive duplicate");}else{fmpz_mpoly_neg(negative.p,it->second.p,CTX);if(!fmpz_mpoly_equal(v.p,negative.p,CTX))throw std::runtime_error("false negative duplicate");}}
   for(auto&[r,v]:*cols[j])rows[r].erase(j);cols[j].reset();duplicates++;
  }else throw std::runtime_error("unknown certificate operation");
 }
 uint32_t active=0;uint64_t terms=0;for(auto&c:cols)if(c&&!c->empty()){active++;for(auto&[r,v]:*c)terms+=fmpz_mpoly_length(v.p,CTX);}
 std::string status=active?"PASS_EXACT_PARTIAL_OPERATION_REPLAY_ONLY_NO_FULL_RANK_UPPER":"PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE";
 if(argc>4&&active){gzFile out=gzopen(argv[4],"wb1");if(!out)throw std::runtime_error("cannot open partial replay state");auto wr=[&](const char*s,size_t n){if(gzwrite(out,s,n)!=(int)n)throw std::runtime_error("state write failure");};auto w32=[&](uint32_t v){wr((char*)&v,4);};auto w64=[&](uint64_t v){wr((char*)&v,8);};w32(0x41533458);w32(0);w32(active);w32(0);
  for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){w32(keys[j]);w32(cols[j]->size());for(auto&[r,v]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(v.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,v.p,k,CTX);for(int q=0;q<3;q++){if(e[q]>UINT32_MAX)throw std::runtime_error("exponent overflow");w32(e[q]);}fmpz_mpoly_get_term_coeff_fmpz(tmp,v.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coefficient(cs);flint_free(cs);w32(coefficient.size());wr(coefficient.data(),coefficient.size());}}}if(gzclose(out)!=Z_OK)throw std::runtime_error("state close failed");
 }
 std::ofstream report(argv[3]);report<<"{\\"status\\":\\""<<status<<"\\",\\"initial_sources\\":"<<ns<<",\\"exact_generic_pivots\\":"<<pivots<<",\\"exact_row_divisions\\":"<<rowdivs<<",\\"exact_column_divisions\\":"<<coldivs<<",\\"exact_duplicate_relations\\":"<<duplicates<<",\\"nonzero_residual_source_columns\\":"<<active<<",\\"remaining_integer_terms\\":"<<terms<<",\\"seconds\\":"<<seconds()<<"}\\n";std::cout<<status<<" "<<pivots<<" "<<active<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
''';Path('work/4828_exact_rank_operation_replayer.cpp').write_text(s)
