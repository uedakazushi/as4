#include "7971_protected_source_ops.hpp"
#include <sys/resource.h>
int main(int argc,char**argv){try{
 if(argc!=6)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();
 auto ops=read_source_ops(argv[2],argv[4],argv[5]);auto donors=actual_protected_donors(argv[1],argv[4],ops);
 ActualInput input(argv[1]);uint64_t cells=0,nn=0,nn_after=0,checks=0;SourceOps accepted;
 std::ofstream scores(std::string(argv[3])+"_scores.jsonl");
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key;auto old=input.read(key,cells);auto before=numerator_terms(old);nn+=before;auto after=before;
  if(ops.count(key)){
   auto out=actual_source_combination(old,ops.at(key),donors);after=numerator_terms(out);
   std::set<uint64_t>words;for(auto&[w,a]:old)words.insert(w);for(auto&[w,a]:out)words.insert(w);
   for(auto&[b,l]:ops.at(key))for(auto&[w,a]:donors.at(b))words.insert(w);
   for(auto w:words){
    std::vector<RatUnit>sum;if(out.count(w))sum.push_back(out.at(w));if(old.count(w))sum.push_back(negate(old.at(w)));
    for(auto&[b,l]:ops.at(key))if(donors.at(b).count(w))sum.push_back(multiply(l,donors.at(b).at(w)));
    if(!cleared_zero(sum))throw std::runtime_error("actual full source preconditioner integer identity");checks++;
   }
   bool take=after<before;
   scores<<"{\"source\":"<<key<<",\"donors\":"<<ops.at(key).size()<<",\"before_NN\":"<<before<<",\"after_NN\":"<<after<<",\"take\":"<<(take?"true":"false")<<"}\n";
   if(take)accepted.emplace(key,ops.at(key));else after=before;
  }
  nn_after+=after;
  if(j%100==0)std::cout<<"SOURCE_PRECONDITION_PREVIEW_COLUMNS "<<j<<" selected "<<accepted.size()<<std::endl;
  rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>1800*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("RESOURCE_PREVIEW_300sec_1800MiB");
 }
 if(input.finish()!=argv[4])throw std::runtime_error("second full actual input RAW/EOF");
 std::string sh;write_source_ops(std::string(argv[3])+"_accepted_ops.bin.gz",argv[4],accepted,sh);
 std::ofstream r(std::string(argv[3])+"_report.json");
 r<<"{\"status\":\"PASS_ACTUAL_SOURCE_PRECONDITIONER_PREVIEW_ALL_CHANGED_ZZ_NO_MATRIX_OPERATION_APPLIED\",\"input_raw_sha256\":\""<<argv[4]<<"\",\"input_ops_raw_sha256\":\""<<argv[5]<<"\",\"accepted_ops_raw_sha256\":\""<<sh<<"\",\"candidate_sources\":"<<ops.size()<<",\"accepted_sources\":"<<accepted.size()<<",\"input_NN\":"<<nn<<",\"predicted_output_NN\":"<<nn_after<<",\"all_changed_actual_source_ZZ\":"<<checks<<",\"targets_unchanged\":true,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
 return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
