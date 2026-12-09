#pragma once
#include <zlib.h>
#include <streambuf>
#include <istream>
#include <ostream>
#include <array>
class As4GzipInputBuffer:public std::streambuf{
 gzFile f=nullptr;std::array<char,65536> buffer{};
 protected:int_type underflow()override{if(gptr()<egptr())return traits_type::to_int_type(*gptr());int n=gzread(f,buffer.data(),buffer.size());if(n<0)throw std::runtime_error("gzip input failure");if(!n)return traits_type::eof();setg(buffer.data(),buffer.data(),buffer.data()+n);return traits_type::to_int_type(*gptr());}
 public:explicit As4GzipInputBuffer(const char*path){f=gzopen(path,"rb");if(!f)throw std::runtime_error("cannot open gzip/plain input");gzbuffer(f,262144);setg(buffer.data(),buffer.data(),buffer.data());}~As4GzipInputBuffer(){if(f)gzclose(f);}
};
class As4GzipInput:public std::istream{As4GzipInputBuffer buffer;public:explicit As4GzipInput(const char*path):std::istream(nullptr),buffer(path){rdbuf(&buffer);exceptions(std::ios::badbit);}};
class As4GzipOutputBuffer:public std::streambuf{
 gzFile f=nullptr;std::array<char,65536> buffer{};bool failed=false;
 bool flush(){auto n=pptr()-pbase();if(n&&gzwrite(f,pbase(),n)!=n){failed=true;return false;}setp(buffer.data(),buffer.data()+buffer.size());return true;}
 protected:int sync()override{return flush()?0:-1;}int_type overflow(int_type c=traits_type::eof())override{if(!flush())return traits_type::eof();if(!traits_type::eq_int_type(c,traits_type::eof())){*pptr()=traits_type::to_char_type(c);pbump(1);}return traits_type::not_eof(c);}
 public:explicit As4GzipOutputBuffer(const char*path){f=gzopen(path,"wb1");if(!f)throw std::runtime_error("cannot open gzip output");gzbuffer(f,262144);setp(buffer.data(),buffer.data()+buffer.size());}bool close(){if(!f)return !failed;bool good=flush();int result=gzclose(f);f=nullptr;return good&&result==Z_OK&&!failed;}~As4GzipOutputBuffer(){if(f)close();}
};
class As4GzipOutput:public std::ostream{As4GzipOutputBuffer buffer;public:explicit As4GzipOutput(const std::string&path):std::ostream(nullptr),buffer(path.c_str()){rdbuf(&buffer);}void close(){if(!buffer.close())setstate(std::ios::badbit);}};
