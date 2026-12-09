#include "7956_zstd_gzip_physical_codec.hpp"
#include "7790_twentyone_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
int main(int argc,char**argv){try{
 if(argc!=4)return 2;std::string path=argv[1];std::unique_ptr<std::istream> source;if((path.size()>=3&&path.substr(path.size()-3)==".gz")||(path.size()>=4&&path.substr(path.size()-4)==".zst"))source=std::make_unique<As4StrictGzipInput>(argv[1]);else source=std::make_unique<std::ifstream>(argv[1],std::ios::binary);DigestInput in(*source);
 if(r32(in)!=0x41533456||r32(in)!=21)throw std::runtime_error("full canonical S21 source image required");auto ns=r32(in),nt=r32(in);if(ns>10000||!nt||nt>1000)throw std::runtime_error("source/target bounds");
 struct Mass{uint32_t key,rows;uint64_t terms,units,first_word;std::string first_q;Powers first_e;};std::vector<Mass>mass;std::vector<uint32_t>zero;std::set<uint32_t>keys;uint64_t allcells=0,allterms=0,sourceunits=0;
 for(size_t j=0;j<ns+nt;j++){
  auto key=r32(in),n=r32(in);if(!keys.insert(key).second)throw std::runtime_error("duplicate role");uint64_t terms=0,units=0,firstword=0;std::string firstq;Powers firste{};
  for(size_t z=0;z<n;z++){
   auto word=r64(in);auto q=text32(in);Powers powers{};in.read((char*)powers.data(),168);if(!z){firstword=word;firstq=q;firste=powers;}if(!in)throw std::runtime_error("truncated exponent vector");auto count=r32(in);terms+=count;
   for(size_t h=0;h<count;h++){auto ex=r32(in),bytes=r32(in);if(count==1&&ex==0){std::string s(bytes,'\0');in.read(s.data(),bytes);if(s=="1")units++;}else in.ignore(bytes);if(!in)throw std::runtime_error("truncated canonical numerator");}
  }
  allcells+=n;allterms+=terms;if(j<ns){mass.push_back({key,n,terms,units,firstword,firstq,firste});if(!n)zero.push_back(key);sourceunits+=units;}
 }
 if(in.peek()!=std::char_traits<char>::eof()||in.finish()!=argv[3])throw std::runtime_error("full actual RAW SHA/EOFCRC required");
 std::ofstream o(argv[2]);o<<"{\"status\":\"PASS_FULL_ACTUAL_CANONICAL_SOURCE_ZERO_COLUMNS_AND_NUMERATOR_MASS_DIAGNOSTIC\",\"input_raw_sha256\":\""<<argv[3]<<"\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_cells\":"<<allcells<<",\"all_NN\":"<<allterms<<",\"known_unit_source_cells\":"<<sourceunits<<",\"actual_zero_source_keys\":[";
 for(size_t i=0;i<zero.size();i++){if(i)o<<",";o<<zero[i];}o<<"],\"source_mass\":[";
 for(size_t i=0;i<mass.size();i++){auto&a=mass[i];if(i)o<<",";o<<"{\"source\":"<<a.key<<",\"rows\":"<<a.rows<<",\"NN\":"<<a.terms<<",\"known_units\":"<<a.units;if(a.rows){o<<",\"first_word\":"<<a.first_word<<",\"unit_part_q\":\""<<a.first_q<<"\",\"unit_part_e\":[";for(size_t h=0;h<21;h++){if(h)o<<",";o<<a.first_e[h];}o<<"]";}o<<"}";}o<<"],\"matrix_operation_applied\":false}\n";
 std::cout<<"FULL_SOURCE_ZERO_MASS_SCAN "<<zero.size()<<" unit "<<sourceunits<<" NN "<<allterms<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
