#include "7956_zstd_gzip_physical_codec.hpp"
#include "7790_twentyone_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
int main(int argc,char**argv){try{
 if(argc!=4)return 2;As4StrictGzipInput source(argv[1]);DigestInput in(source);
 if(r32(in)!=0x41533456||r32(in)!=21)throw std::runtime_error("full canonical S21 source image required");auto ns=r32(in),nt=r32(in);if(ns>10000||!nt||nt>1000)throw std::runtime_error("source/target bounds");
 struct Mass{uint32_t key,rows;uint64_t terms,units;};std::vector<Mass>mass;std::vector<uint32_t>zero;std::set<uint32_t>keys;uint64_t allcells=0,allterms=0,sourceunits=0;
 for(size_t j=0;j<ns+nt;j++){
  auto key=r32(in),n=r32(in);if(!keys.insert(key).second)throw std::runtime_error("duplicate role");uint64_t terms=0,units=0;
  for(size_t z=0;z<n;z++){
   r64(in);text32(in);in.ignore(168);if(!in)throw std::runtime_error("truncated exponent vector");auto count=r32(in);terms+=count;
   for(size_t h=0;h<count;h++){auto ex=r32(in),bytes=r32(in);if(count==1&&ex==0){std::string s(bytes,'\0');in.read(s.data(),bytes);if(s=="1")units++;}else in.ignore(bytes);if(!in)throw std::runtime_error("truncated canonical numerator");}
  }
  allcells+=n;allterms+=terms;if(j<ns){mass.push_back({key,n,terms,units});if(!n)zero.push_back(key);sourceunits+=units;}
 }
 if(in.peek()!=std::char_traits<char>::eof()||in.finish()!=argv[3])throw std::runtime_error("full actual RAW SHA/EOFCRC required");
 std::ofstream o(argv[2]);o<<"{\"status\":\"PASS_FULL_ACTUAL_CANONICAL_SOURCE_ZERO_COLUMNS_AND_NUMERATOR_MASS_DIAGNOSTIC\",\"input_raw_sha256\":\""<<argv[3]<<"\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_cells\":"<<allcells<<",\"all_NN\":"<<allterms<<",\"known_unit_source_cells\":"<<sourceunits<<",\"actual_zero_source_keys\":[";
 for(size_t i=0;i<zero.size();i++){if(i)o<<",";o<<zero[i];}o<<"],\"source_mass\":[";
 for(size_t i=0;i<mass.size();i++){auto&a=mass[i];if(i)o<<",";o<<"{\"source\":"<<a.key<<",\"rows\":"<<a.rows<<",\"NN\":"<<a.terms<<",\"known_units\":"<<a.units<<"}";}o<<"],\"matrix_operation_applied\":false}\n";
 std::cout<<"FULL_SOURCE_ZERO_MASS_SCAN "<<zero.size()<<" unit "<<sourceunits<<" NN "<<allterms<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
