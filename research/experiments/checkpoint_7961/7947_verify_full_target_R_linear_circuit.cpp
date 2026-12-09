#include "7838_S21_AXPY_actual_stream_IO.hpp"
#include <sys/resource.h>
struct CircuitOp { uint32_t type, key; std::map<uint32_t,RatUnit> weights; };
double memoryMB(){rusage u{};getrusage(RUSAGE_SELF,&u);return double(u.ru_maxrss)/1024;}
int main(int argc,char**argv){try{
 if(argc!=6)return 2;initialize_known_unit_context();
 auto start=std::chrono::steady_clock::now();
 auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::string path=argv[2];std::unique_ptr<std::ifstream>plain;
 std::unique_ptr<As4StrictGzipInput>gz;std::unique_ptr<DigestInput>di;
 if(path.size()>=3&&path.substr(path.size()-3)==".gz"){
  gz=std::make_unique<As4StrictGzipInput>(argv[2]);di=std::make_unique<DigestInput>(*gz);
 }else{plain=std::make_unique<std::ifstream>(argv[2],std::ios::binary);di=std::make_unique<DigestInput>(*plain);}
 auto&c=*di;
 if(r32(c)!=0x41533457||r32(c)!=31||r32(c)!=21)throw std::runtime_error("explicit AS4W31 S21 R-linear-circuit context required");
 auto ns=r32(c),nt=r32(c);if(ns>100000||!nt||nt>1000)throw std::runtime_error("bounded source/target role counts");
 auto isha=text32(c);if(isha!=argv[4])throw std::runtime_error("full original source input binding");
 std::vector<uint32_t>keys;std::set<uint32_t>active,targets,all,needed;
 for(size_t i=0;i<ns+nt;i++){
  auto key=r32(c);if(!all.insert(key).second)throw std::runtime_error("duplicate initial role key");
  keys.push_back(key);(i<ns?active:targets).insert(key);
 }
 auto nops=r32(c);if(nops>10000)throw std::runtime_error("bounded circuit operation count");
 std::vector<CircuitOp>ops;uint64_t coefficientcount=0;
 for(size_t i=0;i<nops;i++){
  CircuitOp o;o.type=r32(c);o.key=r32(c);auto n=r32(c);
  if(n>ns+nt)throw std::runtime_error("bounded coefficient list");
  if(o.type==1||o.type==2){
   if(!active.count(o.key))throw std::runtime_error("pivot or AXPY destination must be active SOURCE, never a target");
   needed.insert(o.key);
  }else if(o.type==3){
   if(!targets.count(o.key)||n!=1)throw std::runtime_error("target AXPY role");
  }else throw std::runtime_error("unsupported R circuit operation");
  for(size_t j=0;j<n;j++){
   auto key=r32(c);auto item=readitem(c);
   if(item.word||!nonzero(item.value)||!o.weights.emplace(key,item.value).second)throw std::runtime_error("literal R coefficient or duplicate role");
   if(o.type==1){
    if(key==o.key||!active.count(key))throw std::runtime_error("AXPY donor must be distinct active SOURCE");
    needed.insert(key);
   }else if(o.type==2){
    if(key==o.key||(!active.count(key)&&!targets.count(key)))throw std::runtime_error("source/target update role");
    if(active.count(key))needed.insert(key);
   }else{
    if(!active.count(key))throw std::runtime_error("target AXPY donor must be active SOURCE");
    needed.insert(key);
   }
   coefficientcount++;
  }
  if(o.type==2)active.erase(o.key);ops.push_back(std::move(o));
 }
 if(r32(c)!=UINT32_MAX||text32(c)!="all_full_actual_targets_must_be_zero"||c.peek()!=std::char_traits<char>::eof()||c.finish()!=argv[5])throw std::runtime_error("full circuit footer/RAW SHA/EOFCRC");
 ActualInput input(argv[1]);if(input.version!=21||input.ns!=ns||input.nt!=nt)throw std::runtime_error("actual full input source/target context");
 std::map<uint32_t,Column>data;std::set<uint64_t>words;
 uint64_t incells=0,cachedcells=0,cachedterms=0;
 for(size_t j=0;j<ns+nt;j++){
  uint32_t key;auto col=input.read(key,incells);
  if(key!=keys[j])throw std::runtime_error("actual full input role order differs");
  for(auto&[w,a]:col)words.insert(w);
  if(needed.count(key)||targets.count(key)){
   cachedcells+=col.size();for(auto&[w,a]:col)cachedterms+=fmpz_mpoly_length(a.n.p,CTX);
   data.emplace(key,std::move(col));
  }
  if(memoryMB()>2400)throw std::runtime_error("RESOURCE_SELECTED_INPUT_RSS_2400MiB_NO_PROOF");
  if((j+1)%100==0)std::cout<<"FULL_R_CIRCUIT_INPUT_COLUMNS "<<j+1<<" cached_NN "<<cachedterms<<std::endl;
 }
 if(input.finish()!=isha)throw std::runtime_error("all actual full source and target bytes RAW SHA/EOFCRC");
 for(auto k:needed)if(!data.count(k))throw std::runtime_error("needed original source absent");
 uint64_t identities=0,zero_checks=0,rowsdone=0,badword=0;uint32_t badtarget=0;slong badterms=0;bool success=true;
 for(auto word:words){
  std::map<uint32_t,RatUnit>state;
  for(auto&[key,col]:data){RatUnit a;if(col.count(word))a=col.at(word);state.emplace(key,std::move(a));}
  for(auto&o:ops){
   if(seconds()>600||memoryMB()>2400)throw std::runtime_error("RESOURCE_CIRCUIT_600SECONDS_OR_2400MiB_NO_PROOF");
   if(o.type==1){
    auto old=state.at(o.key),value=old;std::vector<RatUnit>check{negate(old)};
    for(auto&[key,weight]:o.weights){
     auto term=multiply(weight,state.at(key));value=add_or_subtract(value,term,true);check.push_back(term);
    }
    check.push_back(value);if(!cleared_zero(check))throw std::runtime_error("actual source provenance integer identity");
    state[o.key]=std::move(value);identities++;
   }else if(o.type==2){
    auto source=state.at(o.key);
    for(auto&[key,weight]:o.weights){
     auto old=state.at(key),term=multiply(weight,source),value=add_or_subtract(old,term,true);
     if(!cleared_zero({value,negate(old),term}))throw std::runtime_error("actual full source/target update integer identity");
     state[key]=std::move(value);identities++;
    }
    state.erase(o.key);
   }else{
    auto old=state.at(o.key);auto&kv=*o.weights.begin();
    auto term=multiply(kv.second,state.at(kv.first)),value=add_or_subtract(old,term,true);
    if(!cleared_zero({value,negate(old),term}))throw std::runtime_error("actual full target AXPY integer identity");
    state[o.key]=std::move(value);identities++;
   }
  }
  for(auto target:targets){
   zero_checks++;if(nonzero(state.at(target))){
    success=false;badword=word;badtarget=target;badterms=fmpz_mpoly_length(state.at(target).n.p,CTX);break;
   }
  }
  rowsdone++;if(!success)break;
  if(rowsdone%16==0)std::cout<<"FULL_R_CIRCUIT_ZERO_ROWS "<<rowsdone<<" ZZ "<<identities<<std::endl;
 }
 std::ofstream report(std::string(argv[3])+".json");
 report<<"{\"status\":\""<<(success?"PASS_FULL_ACTUAL_TARGET_MEMBERSHIP_BY_R_LINEAR_SOURCE_CIRCUIT_ALL_COORDINATES":"FAIL_FULL_ACTUAL_TARGET_NONZERO_CIRCUIT_IS_NOT_A_MEMBERSHIP_CERTIFICATE")<<"\"";
 auto number=[&](const char*k,uint64_t v){report<<",\""<<k<<"\":"<<v;};
 auto string=[&](const char*k,const std::string&v){report<<",\""<<k<<"\":\""<<v<<"\"";};
 string("full_input_raw_sha256",isha);string("circuit_raw_sha256",argv[5]);
 number("initial_sources",ns);number("targets",nt);number("needed_base_source_columns",needed.size());
 number("literal_R_coefficients",coefficientcount);number("circuit_operations",ops.size());
 number("all_actual_input_cells",incells);number("cached_actual_input_cells",cachedcells);
 number("cached_actual_numerator_terms",cachedterms);number("original_word_rows",words.size());
 number("full_rows_checked",rowsdone);number("exact_integer_update_identities",identities);
 number("final_target_zero_checks",zero_checks);
 if(!success){number("first_bad_word",badword);number("first_bad_target",badtarget);number("first_bad_numerator_terms",badterms);}
 report<<",\"all_full_original_targets_zero\":"<<(success?"true":"false")
       <<",\"full_input_and_circuit_RAW_and_EOF_CRC_checked\":true,\"no_unknown_polynomial_inverse\":true"
       <<",\"peak_RSS_MiB\":"<<memoryMB()<<",\"seconds\":"<<seconds()
       <<",\"scope\":\"Direct full-target R-span membership only if every full final target coordinate is zero. Source provenance and target differences in the source span suffice; no projection equivalence, rank upper bound or AS theorem is assumed.\"}\n";
 std::cout<<(success?"FULL_R_LINEAR_MEMBERSHIP_CERTIFICATE_PASS":"FULL_R_LINEAR_CIRCUIT_NONZERO_NO_MEMBERSHIP_PROOF")<<std::endl;
 return success?0:1;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
