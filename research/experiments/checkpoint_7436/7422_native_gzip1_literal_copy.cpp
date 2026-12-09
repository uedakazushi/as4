#include "6761_gzip_streams.hpp"
#include <fstream>
#include <iostream>
int main(int argc,char**argv){try{if(argc!=3)return 2;std::ifstream in(argv[1],std::ios::binary);if(!in)throw std::runtime_error("input");As4GzipOutput out(argv[2]);char b[65536];while(in.read(b,sizeof(b))||in.gcount())out.write(b,in.gcount());if(!in.eof())throw std::runtime_error("read");out.close();if(!out)throw std::runtime_error("write");return 0;}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
