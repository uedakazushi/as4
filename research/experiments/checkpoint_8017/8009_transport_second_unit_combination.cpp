#include "7956_S21_codec_actual_stream_IO.hpp"
std::map<uint32_t,RatUnit> scalars(const char*path,const char*sha){
 ActualInput in(path);if(in.version!=21||in.ns||in.nt>64)throw std::runtime_error("scalar source roles");
 std::map<uint32_t,RatUnit>out;uint64_t n=0;
 for(size_t j=0;j<in.nt;j++){uint32_t key;auto c=in.read(key,n);if(c.size()!=1||!c.count(0)||!out.emplace(key,c.at(0)).second)throw std::runtime_error("scalar source role");}
 if(in.finish()!=sha)throw std::runtime_error("full scalar RAW hash");return out;
}
int main(int argc,char**argv){try{
 if(argc!=6)return 2;initialize_known_unit_context();auto a=scalars(argv[1],argv[2]),b=scalars(argv[3],argv[4]);if(a.size()!=b.size())throw std::runtime_error("same donor support required");
 std::map<uint32_t,RatUnit>difference;uint32_t anchor=UINT32_MAX;
 for(auto&[key,x]:a){if(!b.count(key))throw std::runtime_error("same donor roles");auto d=add_or_subtract(x,b.at(key),true);if(nonzero(d)){difference.emplace(key,d);if(anchor==UINT32_MAX&&known_unit(d))anchor=key;}}
 std::ofstream report(std::string(argv[5])+".json");report<<"{\"status\":\"CONDITIONAL_CANDIDATE_COEFFICIENT_TRANSPORT_AFTER_FIRST_SOURCE_AXPY_GAUSS_NOT_YET_ACTUAL_UNIT_CHECK\",\"support\":"<<difference.size()<<",\"known_unit_coefficient_anchor\":"<<(anchor==UINT32_MAX?-1:long(anchor));
 if(anchor!=UINT32_MAX){
  StreamWriter out(std::string(argv[5])+"_scalars.bin.gz");out.u32(0x41533456);out.u32(21);out.u32(0);out.u32(difference.size()-1);
  for(auto&[key,d]:difference)if(key!=anchor){auto lambda=negate(divide_by_known_unit(d,difference.at(anchor)));out.u32(key);out.u32(1);out.item(0,lambda);}
  auto h=out.close();report<<",\"scalar_raw_sha256\":\""<<h<<"\"";
 }
 report<<",\"formula\":\"G0(D1)=sum_b (lambda0_b-lambda1_b) G0(C_b); normalization divides only a known unit coefficient\",\"source_operation_applied\":false}\n";
 return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
