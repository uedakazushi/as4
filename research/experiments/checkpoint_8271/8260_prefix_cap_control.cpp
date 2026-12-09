#include "7967_complete_source_image_virtual_input.hpp"
#include "8260_diagnostic_prefix_writer.hpp"
int main(int argc,char**argv){try{
 if(argc!=2)return 2;As4DiagnosticPrefixBuffer b(argv[1]);std::ostream out(&b);out.exceptions(std::ios::badbit|std::ios::failbit);std::string block(1048576,'A');
 try{for(size_t j=0;j<257;j++)out.write(block.data(),block.size());}
 catch(const std::runtime_error&e){if(std::string(e.what())=="DIAGNOSTIC_PREFIX_COMPLETE_NOT_A_MATRIX")return 0;throw;}
 return 3;
}catch(...){return 1;}}
