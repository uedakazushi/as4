#pragma once
#include <streambuf>
#include <openssl/sha.h>
#include <string>
struct As4Sha256Buffer:std::streambuf{SHA256_CTX ctx;uint64_t bytes=0;As4Sha256Buffer(){SHA256_Init(&ctx);}std::streamsize xsputn(const char*s,std::streamsize n)override{SHA256_Update(&ctx,s,n);bytes+=n;return n;}int overflow(int ch)override{if(ch!=traits_type::eof()){char c=ch;SHA256_Update(&ctx,&c,1);bytes++;}return ch;}std::string finish(){unsigned char out[32];SHA256_Final(out,&ctx);static const char*hex="0123456789abcdef";std::string s;for(auto c:out){s+=hex[c>>4];s+=hex[c&15];}return s;}};
