#pragma once
#include "7191_fifteen_unit_stream_IO.hpp"
class BatchGzipOutputBuffer:public std::streambuf{
 gzFile f=nullptr;std::array<char,65536> buffer{};bool failed=false;
 bool flush(){auto n=pptr()-pbase();if(n&&gzwrite(f,pbase(),n)!=n){failed=true;return false;}setp(buffer.data(),buffer.data()+buffer.size());return true;}
 protected:int sync()override{return flush()?0:-1;}int_type overflow(int_type c=traits_type::eof())override{if(!flush())return traits_type::eof();if(!traits_type::eq_int_type(c,traits_type::eof())){*pptr()=traits_type::to_char_type(c);pbump(1);}return traits_type::not_eof(c);}
 public:BatchGzipOutputBuffer(const char*path,int level){if(level<1||level>9)throw std::runtime_error("gziplevel");std::string mode="wb"+std::to_string(level);f=gzopen(path,mode.c_str());if(!f)throw std::runtime_error("cannotopenbatchgzip");gzbuffer(f,262144);setp(buffer.data(),buffer.data()+buffer.size());}bool close(){if(!f)return !failed;bool good=flush();int result=gzclose(f);f=nullptr;return good&&result==Z_OK&&!failed;}~BatchGzipOutputBuffer(){if(f)close();}
};
class BatchGzipOutput:public std::ostream{BatchGzipOutputBuffer buffer;public:BatchGzipOutput(const std::string&path,int level):std::ostream(nullptr),buffer(path.c_str(),level){rdbuf(&buffer);}void close(){if(!buffer.close())setstate(std::ios::badbit);}};
