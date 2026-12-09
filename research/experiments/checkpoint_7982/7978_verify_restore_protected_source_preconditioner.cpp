#include "7971_protected_source_ops.hpp"
#include <sys/resource.h>
int main(int argc,char**argv){try{
 if(argc!=9)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();
 std::string mode=argv[8];bool restore=mode=="restore";if(!restore&&mode!="verify")throw std::runtime_error("verify or restore required");
 auto ops=read_source_ops(argv[2],argv[5],argv[6]);auto donors=actual_protected_donors(argv[1],argv[5],ops);
 ActualInput input(argv[1]);std::unique_ptr<ActualInput>output;std::unique_ptr<StreamWriter>writer;
 std::string final=argv[3],temp=final+".incomplete";
 if(restore){
  if(std::filesystem::exists(final)||std::filesystem::exists(temp))throw std::runtime_error("restoration must not overwrite");
  writer=std::make_unique<StreamWriter>(temp);writer->u32(0x41533456);writer->u32(21);writer->u32(input.ns);writer->u32(input.nt);
 }else{output=std::make_unique<ActualInput>(argv[3]);if(output->ns!=input.ns||output->nt!=input.nt||output->version!=21)throw std::runtime_error("source roles unchanged by E");}
 uint64_t incells=0,outcells=0,identities=0,compared=0,nn=0;std::set<uint64_t>rows;bool targets_unchanged=true;
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key,ok;auto old=input.read(key,incells);Column actual;
  if(restore)actual=ops.count(key)?actual_source_combination(old,ops.at(key),donors):old;
  else{actual=output->read(ok,outcells);if(ok!=key)throw std::runtime_error("actual output source/target order");}
  if(!ops.count(key)){
   if(old.size()!=actual.size())throw std::runtime_error("unchanged source/target size");
   for(auto&[w,a]:old){if(!actual.count(w)||!same_canonical(a,actual.at(w)))throw std::runtime_error("unchanged actual source or target coefficient");compared++;}
  }else{
   if(j>=input.ns)throw std::runtime_error("target must remain unchanged");
   std::set<uint64_t>words;for(auto&[w,a]:old)words.insert(w);for(auto&[w,a]:actual)words.insert(w);for(auto&[b,l]:ops.at(key))for(auto&[w,a]:donors.at(b))words.insert(w);
   for(auto w:words){
    std::vector<RatUnit>sum;if(actual.count(w))sum.push_back(actual.at(w));if(old.count(w))sum.push_back(negate(old.at(w)));
    for(auto&[b,l]:ops.at(key))if(donors.at(b).count(w))sum.push_back(multiply(l,donors.at(b).at(w)));
    if(!cleared_zero(sum))throw std::runtime_error("actual output minus old plus literal source combination is nonzero over ZZ");identities++;
   }
  }
  nn+=numerator_terms(actual);for(auto&[w,a]:actual)rows.insert(w);if(restore){writecol(*writer,key,actual);outcells+=actual.size();}
  if(j%100==0)std::cout<<"SOURCE_E_LITERAL_"<<mode<<"_COLUMNS "<<j<<" ZZ "<<identities<<std::endl;
  rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>1800*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("RESOURCE_SOURCE_E_REPLAY_300sec_1800MiB");
 }
 if(input.finish()!=argv[5])throw std::runtime_error("all actual full input RAW/EOF");auto sha=restore?writer->close():output->finish();
 if(sha!=argv[7])throw std::runtime_error("all actual full output RAW/EOF");
 if(restore)std::filesystem::rename(temp,final);
 std::ofstream r(std::string(argv[4])+".json");
 r<<"{\"status\":\"PASS_PROTECTED_SOURCE_E_ALL_ACTUAL_INPUT_OUTPUT_AND_CHANGED_ZZ_"<<mode<<"\",\"mode\":\""<<mode<<"\",\"input_raw_sha256\":\""<<argv[5]<<"\",\"literal_ops_raw_sha256\":\""<<argv[6]<<"\",\"output_raw_sha256\":\""<<sha<<"\",\"sources\":"<<input.ns<<",\"targets\":"<<input.nt<<",\"actual_changed_source_ZZ\":"<<identities<<",\"unchanged_actual_cells_compared\":"<<compared<<",\"output_cells\":"<<outcells<<",\"output_rows\":"<<rows.size()<<",\"output_NN\":"<<nn<<",\"all_targets_unchanged\":true,\"invertible_protected_source_transformation\":true,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
