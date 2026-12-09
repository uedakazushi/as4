#include "7971_protected_source_ops.hpp"
#include <sys/stat.h>
#include <sys/resource.h>
#include "8111_compressed_inherited_FD_writer_logical4.hpp"
int main(int argc,char**argv){try{
 if(argc!=8)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();
 std::string destination=argv[3];if(destination.rfind("/proc/self/fd/",0)!=0)throw std::runtime_error("parent-owned inherited empty RAW descriptor required");
 int fd=std::stoi(destination.substr(14));struct stat st{};
 if(fstat(fd,&st)||st.st_size)throw std::runtime_error("RAW destination must be fresh and empty");
 auto ops=read_source_ops(argv[2],argv[4],argv[5]);auto donors=actual_protected_donors(argv[1],argv[4],ops);
 ActualInput input(argv[1]);RawImageWriter compressed(destination);As4ImageDigest&out=compressed.hash;
 out.u32(0x41533456);out.u32(21);out.u32(input.ns);out.u32(input.nt);
 uint64_t cells=0,outcells=0,nn=0;
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key;auto col=input.read(key,cells);if(ops.count(key))col=actual_source_combination(col,ops.at(key),donors);
  out.col(key,col);compressed.guard();outcells+=col.size();nn+=numerator_terms(col);
  rusage u{};getrusage(RUSAGE_SELF,&u);
  if(out.bytes()>4ULL*1024*1024*1024||u.ru_maxrss>768*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded full source E RAW cache materialization");
 }
 if(input.finish()!=argv[4])throw std::runtime_error("complete source E cache input RAW/EOF");
 if(compressed.close()!=argv[6])throw std::runtime_error("complete source E cache ALL source AND target RAW mismatch");
 std::ofstream r(argv[7]);r<<"{\"status\":\"PASS_COMPLETE_SOURCE_E_RAW_CACHE_EXACT_KNOWN_OUTPUT_SHA\",\"sources\":"<<input.ns<<",\"targets\":"<<input.nt<<",\"cells\":"<<outcells<<",\"NN\":"<<nn<<",\"RAW_bytes\":"<<out.bytes()<<",\"raw_sha256\":\""<<argv[6]<<"\",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
