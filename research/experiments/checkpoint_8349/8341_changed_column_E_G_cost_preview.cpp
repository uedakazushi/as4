#include "7971_protected_source_ops.hpp"
#include <sys/resource.h>
#include <chrono>
// This tool stores no matrix and proves no module membership. It selects source
// operations by their exact full-column cost after an unchanged unit pivot.
int main(int argc,char**argv){try{
 if(argc!=10)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();
 std::string prefix=argv[4],isha=argv[5];uint32_t ka=std::stoul(argv[8]);uint64_t pr=std::stoull(argv[9]);
 if(std::filesystem::exists(prefix+"_report.json"))throw std::runtime_error("fresh preview prefix required");
 auto ops=read_source_ops(argv[2],isha,argv[6]);
 ActualInput scalar(argv[3]);if(scalar.version!=21||scalar.ns||!scalar.nt||scalar.nt>64)throw std::runtime_error("unit scalar context");
 std::map<uint32_t,RatUnit>lambda;uint64_t sc=0;
 for(size_t j=0;j<scalar.nt;j++){uint32_t key;auto col=scalar.read(key,sc);if(key==ka||col.size()!=1||!col.count(0)||!lambda.emplace(key,col.at(0)).second)throw std::runtime_error("unit donor roles");}
 if(scalar.finish()!=argv[7])throw std::runtime_error("unit scalar whole SHA");
 std::set<uint32_t>need{ka},sources;for(auto&[key,a]:lambda)need.insert(key);
 for(auto&[key,weights]:ops){if(key==ka||lambda.count(key))throw std::runtime_error("unit construction donors must be protected from E");for(auto&[b,a]:weights)need.insert(b);}
 ActualInput first(argv[1]);if(first.version!=21||!first.ns||!first.nt)throw std::runtime_error("S21 actual source/target header");
 auto ns=first.ns,nt=first.nt;std::map<uint32_t,Column>data;uint64_t cells=0;std::set<uint32_t>unique;
 auto guard=[&](){rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>768*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>480)throw std::runtime_error("BOUNDED_COMBINED_PREVIEW_480sec_768MiB");};
 for(size_t j=0;j<ns+nt;j++){guard();uint32_t key;auto col=first.read(key,cells);if(!unique.insert(key).second)throw std::runtime_error("duplicate key");if(j<ns)sources.insert(key);if(need.count(key))data.emplace(key,std::move(col));}
 if(first.finish()!=isha)throw std::runtime_error("first whole input SHA");
 for(auto key:need)if(!sources.count(key))throw std::runtime_error("target or absent column used as donor/pivot");
 for(auto&[key,w]:ops)if(!sources.count(key))throw std::runtime_error("target used as E destination");
 auto pivot=actual_source_combination(data.at(ka),lambda,data);
 if(!pivot.count(pr)||!known_unit(pivot.at(pr)))throw std::runtime_error("actual constructed pivot is not known unit");auto p=pivot.at(pr);

 uint64_t checks=0;SourceOps accepted;As4ImageDigest canonical,Eimage;
 for(auto h:{&canonical,&Eimage}){h->u32(0x41533456);h->u32(21);h->u32(ns);h->u32(nt);}
 auto eliminate=[&](const Column&old){Column c=old;RatUnit mu;if(old.count(pr))mu=divide_by_known_unit(old.at(pr),p);if(nonzero(mu))for(auto&[w,a]:pivot){auto term=multiply(mu,a);auto it=c.find(w);if(it==c.end())c.emplace(w,negate(term));else{auto v=add_or_subtract(it->second,term,true);if(nonzero(v))it->second=std::move(v);else c.erase(it);}}if(c.count(pr))throw std::runtime_error("Gauss row did not cancel");return c;};
 uint64_t inNN=0,eNN=0,ordinaryCandidateNN=0,selectedCandidateNN=0,ordinaryCandidateBytes=0,selectedCandidateBytes=0;
 std::ofstream scores(prefix+"_scores.jsonl");ActualInput input(argv[1]);cells=0;
 if(input.version!=21||input.ns!=ns||input.nt!=nt)throw std::runtime_error("second context");
 for(size_t j=0;j<ns+nt;j++){
  guard();uint32_t key;auto old=input.read(key,cells);canonical.col(key,old);inNN+=numerator_terms(old);bool take=false;Column pre;
  if(ops.count(key)){
   uint64_t gn=0,gb=0;
   {auto g=eliminate(old);As4ImageDigest cost;cost.col(key,g);gn=numerator_terms(g);gb=cost.bytes();}
   pre=actual_source_combination(old,ops.at(key),data);
   std::set<uint64_t>words;for(auto&[w,a]:old)words.insert(w);for(auto&[w,a]:pre)words.insert(w);for(auto&[b,a]:ops.at(key))for(auto&[w,c]:data.at(b))words.insert(w);
   for(auto w:words){std::vector<RatUnit>sum;if(pre.count(w))sum.push_back(pre.at(w));if(old.count(w))sum.push_back(negate(old.at(w)));for(auto&[b,a]:ops.at(key))if(data.at(b).count(w))sum.push_back(multiply(a,data.at(b).at(w)));if(!cleared_zero(sum))throw std::runtime_error("E full-column ZZ identity");checks++;}
   auto post=eliminate(pre);As4ImageDigest ec,egc,oldc;ec.col(key,pre);egc.col(key,post);oldc.col(key,old);
   auto en=numerator_terms(pre),egnn=numerator_terms(post);take=egnn<gn&&egc.bytes()<gb;
   ordinaryCandidateNN+=gn;ordinaryCandidateBytes+=gb;selectedCandidateNN+=take?egnn:gn;selectedCandidateBytes+=take?egc.bytes():gb;
   scores<<"{\"source\":"<<key<<",\"donors\":"<<ops.at(key).size()<<",\"before_NN\":"<<numerator_terms(old)<<",\"E_NN\":"<<en<<",\"ordinary_G_NN\":"<<gn<<",\"E_G_NN\":"<<egnn<<",\"before_RAW_bytes\":"<<oldc.bytes()<<",\"E_RAW_bytes\":"<<ec.bytes()<<",\"ordinary_G_RAW_bytes\":"<<gb<<",\"E_G_RAW_bytes\":"<<egc.bytes()<<",\"take\":"<<(take?"true":"false")<<"}\n";
   if(take)accepted.emplace(key,ops.at(key));
  }
  Eimage.col(key,take?pre:old);eNN+=numerator_terms(take?pre:old);
  if(eNN>60000000||Eimage.bytes()>6ULL*1024*1024*1024)throw std::runtime_error("unchanged E admission 60M / 6GiB cost bound");
  if(j%25==0)std::cout<<"CHANGED_ONLY_COMBINED_COLUMNS "<<j<<" accepted "<<accepted.size()<<std::endl;
 }
 if(input.finish()!=isha||canonical.finish()!=isha||canonical.bytes()!=input.digest->bytes())throw std::runtime_error("whole canonical input SHA");
 auto esha=Eimage.finish();std::string oh;write_source_ops(prefix+"_accepted_ops.bin.gz",isha,accepted,oh);
 std::ofstream r(prefix+"_report.json");r<<"{\"status\":\"PASS_CHANGED_COLUMN_E_THEN_G_EXACT_COST_DECREASE_AND_WHOLE_E_CANONICAL_SIZE_NO_MATRIX_PROOF\",\"input_raw_sha256\":\""<<isha<<"\",\"input_ops_raw_sha256\":\""<<argv[6]<<"\",\"unit_scalar_raw_sha256\":\""<<argv[7]<<"\",\"source_a\":"<<ka<<",\"pivot_word\":"<<pr<<",\"candidate_sources\":"<<ops.size()<<",\"accepted_sources\":"<<accepted.size()<<",\"accepted_ops_raw_sha256\":\""<<oh<<"\",\"input_NN\":"<<inNN<<",\"input_RAW_bytes\":"<<canonical.bytes()<<",\"predicted_output_NN\":"<<eNN<<",\"predicted_output_RAW_bytes\":"<<Eimage.bytes()<<",\"predicted_E_raw_sha256\":\""<<esha<<"\",\"GG_NN_saved_on_selected_columns\":"<<ordinaryCandidateNN-selectedCandidateNN<<",\"GG_RAW_bytes_saved_on_selected_columns\":"<<ordinaryCandidateBytes-selectedCandidateBytes<<",\"global_GG_total_cost_computed\":false,\"all_changed_actual_source_ZZ\":"<<checks<<",\"unit_construction_sources_protected\":true,\"targets_unchanged_by_E\":true,\"matrix_operation_applied\":false,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
