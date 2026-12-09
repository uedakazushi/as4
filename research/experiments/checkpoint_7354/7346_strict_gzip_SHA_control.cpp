#include "7191_fifteen_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <iostream>
int main(int argc,char**argv){try{if(argc!=3)return 2;As4StrictGzipInput gz(argv[1]);DigestInput in(gz);char b[65536];while(in.read(b,sizeof(b))||in.gcount()){}if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("EOF");auto sha=in.finish();if(sha!=argv[2])throw std::runtime_error("SHA");std::cout<<"PASS_FULL_RAW_SHA_AND_STRICT_GZIP_READ\n";return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
