#pragma once
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <zlib.h>
#include <openssl/evp.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
uint32_t r32(std::istream&in){uint32_t n;in.read((char*)&n,4);if(!in)throw std::runtime_error("truncated u32");return n;}
uint64_t r64(std::istream&in){uint64_t n;in.read((char*)&n,8);if(!in)throw std::runtime_error("truncated u64");return n;}
std::string text32(std::istream&in){auto n=r32(in);if(n>10000000)throw std::runtime_error("text length bound");std::string s(n,0);in.read(s.data(),n);if(!in)throw std::runtime_error("truncated text");return s;}
class As4StrictGzipInputBuffer:public std::streambuf{gzFile f=nullptr;std::array<char,65536>buffer{};protected:int_type underflow()override{if(gptr()<egptr())return traits_type::to_int_type(*gptr());int n=gzread(f,buffer.data(),buffer.size());int error=Z_OK;gzerror(f,&error);if(n<0||(error!=Z_OK&&error!=Z_STREAM_END))throw std::runtime_error("strict gzip read failure or incomplete trailer");if(!n)return traits_type::eof();setg(buffer.data(),buffer.data(),buffer.data()+n);return traits_type::to_int_type(*gptr());}public:explicit As4StrictGzipInputBuffer(const char*p){f=gzopen(p,"rb");if(!f)throw std::runtime_error("strict gzip open");gzbuffer(f,262144);setg(buffer.data(),buffer.data(),buffer.data());}~As4StrictGzipInputBuffer(){if(f)gzclose(f);}};
class As4StrictGzipInput:public std::istream{As4StrictGzipInputBuffer buffer;public:explicit As4StrictGzipInput(const char*p):std::istream(nullptr),buffer(p){rdbuf(&buffer);exceptions(std::ios::badbit);}};
class DigestInputBuf:public std::streambuf{std::istream&in;EVP_MD_CTX*h;char buffer[65536];public:uint64_t bytes=0;DigestInputBuf(std::istream&i):in(i),h(EVP_MD_CTX_new()){if(!h||EVP_DigestInit_ex(h,EVP_sha256(),nullptr)!=1)throw std::runtime_error("inputSHAinit");setg(buffer,buffer,buffer);}~DigestInputBuf(){EVP_MD_CTX_free(h);}int_type underflow()override{if(gptr()<egptr())return traits_type::to_int_type(*gptr());in.read(buffer,sizeof(buffer));auto n=in.gcount();if(!n)return traits_type::eof();if(EVP_DigestUpdate(h,buffer,n)!=1)throw std::runtime_error("inputSHAupdate");bytes+=n;setg(buffer,buffer,buffer+n);return traits_type::to_int_type(*gptr());}std::string finish(){unsigned char d[32];unsigned n;if(EVP_DigestFinal_ex(h,d,&n)!=1||n!=32)throw std::runtime_error("inputSHAfinal");std::string s;for(auto c:d){s+="0123456789abcdef"[c>>4];s+="0123456789abcdef"[c&15];}return s;}};
class DigestInput:public std::istream{DigestInputBuf buffer;public:DigestInput(std::istream&i):std::istream(nullptr),buffer(i){rdbuf(&buffer);exceptions(std::ios::badbit);}std::string finish(){return buffer.finish();}uint64_t bytes()const{return buffer.bytes;}};
