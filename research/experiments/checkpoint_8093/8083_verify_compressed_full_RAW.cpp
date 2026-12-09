#include "7971_protected_source_ops.hpp"
int main(int argc,char**argv){try{
 if(argc!=5)return 2;As4StrictGzipInput compressed(argv[1]);DigestInput input(compressed);
 auto magic=r32(input),version=r32(input),ns=r32(input),nt=r32(input);
 if(magic!=0x41533456||version!=21||!nt)throw std::runtime_error("compressed full-source header");
 uint64_t expected=std::stoull(argv[3]);if(expected>3ULL*1024*1024*1024)throw std::runtime_error("compressed logical RAW 3GiB admission");
 char block[1048576];while(input){input.read(block,sizeof(block));if(input.bytes()>expected)throw std::runtime_error("compressed RAW size overflow");}
 auto sha=input.finish();if(input.bytes()!=expected||sha!=argv[2])throw std::runtime_error("compressed all RAW SHA or size mismatch");
 std::ofstream out(argv[4]);out<<"{\"status\":\"PASS_STRICT_SINGLE_ZSTD_FRAME_ALL_LOGICAL_RAW_SHA_SIZE_HEADER\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"RAW_bytes\":"<<input.bytes()<<",\"raw_sha256\":\""<<sha<<"\"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
