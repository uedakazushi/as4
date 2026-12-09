#include "7971_protected_source_ops.hpp"
#include <sys/stat.h>
struct RawImageWriter{std::ofstream raw;As4ImageDigest hash;uint64_t bytes=0;RawImageWriter(const std::string&p):raw(p,std::ios::binary){hash.mirror=&raw;}void u32(uint32_t n){hash.u32(n);bytes=hash.bytes();}void item(uint64_t w,const RatUnit&a){hash.item(w,a);bytes=hash.bytes();if(bytes>2ULL*1024*1024*1024)throw std::runtime_error("RAW_CACHE_2GiB_LIMIT");}std::string close(){raw.flush();if(!raw)throw std::runtime_error("RAW cache write");bytes=hash.bytes();return hash.finish();}};
void writecol(RawImageWriter&w,uint32_t key,const Column&c){w.u32(key);w.u32(c.size());for(auto&[word,a]:c)w.item(word,a);}
#include <sys/resource.h>

#include <sys/resource.h>
int main(int argc,char**argv){try{
 if(argc!=7)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();
 auto ops=read_source_ops(argv[2],argv[4],argv[5]);auto donors=actual_protected_donors(argv[1],argv[4],ops);
 ActualInput input(argv[1]);std::string final=std::string(argv[3])+"_matrix.bin.zst",temp=final+".incomplete";
 std::string rawfd=argv[6];if(rawfd.rfind("/proc/self/fd/",0)!=0)throw std::runtime_error("inherited RAW FD required");struct stat st{};if(fstat(std::stoi(rawfd.substr(14)),&st)||st.st_size)throw std::runtime_error("fresh empty RAW FD required");if(std::filesystem::exists(std::string(argv[3])+"_report.json"))throw std::runtime_error("fresh prefix required");
 RawImageWriter out(rawfd);out.u32(0x41533456);out.u32(21);out.u32(input.ns);out.u32(input.nt);
 uint64_t cells=0,outcells=0,nn=0,weights=0;std::set<uint64_t>rows;
 for(auto&[key,ws]:ops)weights+=ws.size();
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key;auto col=input.read(key,cells);
  if(ops.count(key))col=actual_source_combination(col,ops.at(key),donors);
  nn+=numerator_terms(col);outcells+=col.size();for(auto&[w,a]:col)rows.insert(w);
  rusage u{};getrusage(RUSAGE_SELF,&u);
  if(nn>60000000||u.ru_maxrss>768*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>180)throw std::runtime_error("RESOURCE_PURE_SOURCE_E_60M_768MiB_180sec");
  if(std::filesystem::space(std::filesystem::path(final).parent_path()).available<32ULL*1024*1024)throw std::runtime_error("RESOURCE_SOURCE_E_FREE32MiB");
  writecol(out,key,col);if(j%100==0)std::cout<<"PURE_SOURCE_E_CANDIDATE_COLUMNS "<<j<<" NN "<<nn<<std::endl;
 }
 if(input.finish()!=argv[4])throw std::runtime_error("second actual source input RAW");auto sha=out.close();
 std::ofstream r(std::string(argv[3])+"_report.json");
 r<<"{\"status\":\"CANDIDATE_PROTECTED_SOURCE_E_ALL_OUTPUT_REPLAY_PENDING\",\"input_raw_sha256\":\""<<argv[4]<<"\",\"literal_ops_raw_sha256\":\""<<argv[5]<<"\",\"output_raw_sha256\":\""<<sha<<"\",\"sources\":"<<input.ns<<",\"targets\":"<<input.nt<<",\"changed_sources\":"<<ops.size()<<",\"source_AXPY_summands\":"<<weights<<",\"output_cells\":"<<outcells<<",\"output_rows\":"<<rows.size()<<",\"output_NN\":"<<nn<<",\"output_RAW_bytes\":"<<out.bytes<<",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
