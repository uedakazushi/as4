#include "7971_protected_source_ops.hpp"
#include "8083_compressed_inherited_FD_writer.hpp"
int main(int argc,char**argv){try{
 if(argc!=3)return 2;RawImageWriter out(argv[1]);std::string mode=argv[2];
 if(mode=="logical")out.hash.n=RawImageWriter::logical_limit+1;
 else if(mode=="physical"){if(ftruncate(out.fd,RawImageWriter::physical_limit+1))return 3;}
 else return 2;
 out.guard();return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
