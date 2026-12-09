#include "7956_S21_codec_actual_stream_IO.hpp"
#include <chrono>
uint64_t terms(const Column&c){uint64_t n=0;for(auto&[w,a]:c)n+=fmpz_mpoly_length(a.n.p,CTX);return n;}
int main(int argc,char**argv){try{
 if(argc!=4)return 2;initialize_known_unit_context();auto started=std::chrono::steady_clock::now();
 ActualInput input(argv[1]);if(input.version!=21||input.nt!=3)throw std::runtime_error("requires full S21 matrix with all three actual targets");
 std::map<uint32_t,Column>T;std::set<uint32_t>keys;uint64_t cells=0;
 for(size_t j=0;j<input.ns+input.nt;j++){uint32_t key;auto c=input.read(key,cells);if(!keys.insert(key).second)throw std::runtime_error("duplicate source/target key");if(j>=input.ns){if(key!=6000+j-input.ns)throw std::runtime_error("fixed target role order");T.emplace(key,std::move(c));}}
 auto ih=input.finish();if(ih!=argv[3])throw std::runtime_error("full original RAW SHA/CRC/EOF");
 RatUnit lambda;fmpq_set_si(lambda.q,1,2);lambda.e[0]=-1;lambda.e[1]=-3;lambda.e[18]=1;fmpz_mpoly_one(lambda.n.p,CTX);
 if(!known_unit(lambda))throw std::runtime_error("fixed lambda must be a known unit");
 Column Z=T.at(6001);for(auto&[w,a]:T.at(6002)){
  auto term=multiply(lambda,a);auto it=Z.find(w);
  if(it==Z.end())Z.emplace(w,term);else{auto v=add_or_subtract(it->second,term,false);if(nonzero(v))it->second=std::move(v);else Z.erase(it);}
 }
 std::set<uint64_t>words;for(auto key:{6001,6002})for(auto&[w,a]:T.at(key))words.insert(w);
 for(auto w:words){std::vector<RatUnit>v;if(Z.count(w))v.push_back(Z.at(w));if(T.at(6001).count(w))v.push_back(negate(T.at(6001).at(w)));if(T.at(6002).count(w))v.push_back(negate(multiply(lambda,T.at(6002).at(w))));if(!cleared_zero(v))throw std::runtime_error("actual anti-invariant target integer identity");}
 std::string prefix=argv[2];StreamWriter out(prefix+"_target_only.bin.gz");out.u32(0x41533456);out.u32(21);out.u32(0);out.u32(1);writecol(out,9000,Z);auto oh=out.close();
 std::ofstream r(prefix+".json");r<<"{\"status\":\"PASS_ACTUAL_TARGET_LINEAR_COMBINATION_PREVIEW_ONLY_NO_MODULE_OPERATION\","
 <<"\"input_raw_sha256\":\""<<ih<<"\",\"input_source_count\":"<<input.ns<<",\"all_actual_input_cells\":"<<cells
 <<",\"lambda\":\"(2*k+1)/(2*k*tau^3)\",\"target1_NN\":"<<terms(T.at(6001))<<",\"target2_NN\":"<<terms(T.at(6002))
 <<",\"combined_target_NN\":"<<terms(Z)<<",\"combined_target_rows\":"<<Z.size()<<",\"all_actual_combination_ZZ_identities\":"<<words.size()
 <<",\"combined_target_zero\":"<<(Z.empty()?"true":"false")<<",\"target_only_RAW_sha256\":\""<<oh
 <<"\",\"all_source_module_retained_elsewhere\":true,\"original_target_membership_proved\":false,\"matrix_operation_applied\":false,\"seconds\":"
 <<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<"}\n";
 std::cout<<"ANTI_INVARIANT_TARGET_PREVIEW "<<terms(T.at(6001))<<" + "<<terms(T.at(6002))<<" -> "<<terms(Z)<<" rows "<<Z.size()<<std::endl;
 return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
