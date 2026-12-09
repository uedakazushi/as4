#pragma once
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq.h>
#include <openssl/evp.h>
#include <array>
#include <string>
#include <set>
#include <fstream>
#include <iostream>
#include <chrono>
#include <filesystem>
#include <stdexcept>
#include "6761_gzip_streams.hpp"
static fmpz_mpoly_ctx_t CX;
struct P{fmpz_mpoly_t p;P(){fmpz_mpoly_init(p,CX);}P(const P&a){fmpz_mpoly_init(p,CX);fmpz_mpoly_set(p,a.p,CX);}P(P&&a)noexcept{fmpz_mpoly_init(p,CX);fmpz_mpoly_swap(p,a.p,CX);}~P(){fmpz_mpoly_clear(p,CX);}P&operator=(P&&a)noexcept{fmpz_mpoly_swap(p,a.p,CX);return *this;}P&operator=(const P&a){fmpz_mpoly_set(p,a.p,CX);return *this;}};
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("truncated32");return v;}uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("truncated64");return v;}
std::string rstr(std::istream&f){auto n=r32(f);std::string s(n,0);f.read(s.data(),n);if(!f)throw std::runtime_error("truncated text");return s;}
struct Cell{uint64_t word;std::string q;std::array<int64_t,15> e{};P n;};
Cell readcell(std::istream&f,unsigned factors){Cell a;a.word=r64(f);a.q=rstr(f);fmpq_t q;fmpq_init(q);if(fmpq_set_str(q,a.q.c_str(),10)||fmpq_is_zero(q))throw std::runtime_error("invalid nonzero QQ scalar");fmpq_clear(q);f.read((char*)a.e.data(),factors*8);if(!f)throw std::runtime_error("truncated powers");auto nn=r32(f);fmpz_t z;fmpz_init(z);for(uint32_t i=0;i<nn;i++){auto ex=r32(f);auto text=rstr(f);if(ex>>16||fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("invalid original bivariate integer term");ulong e[2]={ex&255,ex>>8};fmpz_mpoly_set_coeff_fmpz_ui(a.n.p,z,e,CX);}fmpz_clear(z);if(fmpz_mpoly_length(a.n.p,CX)!=nn||!nn)throw std::runtime_error("duplicate/zero source term or zero stored value");return a;}
class Writer{As4GzipOutput f;EVP_MD_CTX*h;public:uint64_t bytes=0;explicit Writer(const std::string&path):f(path),h(EVP_MD_CTX_new()){if(!h||EVP_DigestInit_ex(h,EVP_sha256(),nullptr)!=1)throw std::runtime_error("SHA init");}~Writer(){EVP_MD_CTX_free(h);}void put(const void*p,size_t n){f.write((const char*)p,n);if(!f||EVP_DigestUpdate(h,p,n)!=1)throw std::runtime_error("output/hash failure");bytes+=n;}void u32(uint32_t x){put(&x,4);}void u64(uint64_t x){put(&x,8);}void str(const std::string&s){u32(s.size());put(s.data(),s.size());}void polynomial(const P&p){auto n=fmpz_mpoly_length(p.p,CX);u32(n);fmpz_t z;fmpz_init(z);for(slong i=0;i<n;i++){ulong e[2];fmpz_mpoly_get_term_exp_ui(e,p.p,i,CX);if(e[0]>255||e[1]>255)throw std::runtime_error("exponent overflow");u32(e[0]|(e[1]<<8));fmpz_mpoly_get_term_coeff_fmpz(z,p.p,i,CX);char*t=fmpz_get_str(nullptr,10,z);str(t);flint_free(t);}fmpz_clear(z);}void cell(const Cell&a,unsigned nf){u64(a.word);str(a.q);put(a.e.data(),nf*8);polynomial(a.n);}std::string close(){f.close();if(!f)throw std::runtime_error("gzip footer failure");unsigned char d[32];unsigned n;if(EVP_DigestFinal_ex(h,d,&n)!=1||n!=32)throw std::runtime_error("SHA final");const char*hex="0123456789abcdef";std::string out;for(auto c:d){out+=hex[c>>4];out+=hex[c&15];}return out;}};
P poly(const char*s){P p;const char*names[2]={"k","tau"};if(fmpz_mpoly_set_str_pretty(p.p,s,names,CX))throw std::runtime_error("factor parse");return p;}
P reconstruct(const Cell&a,const std::array<P,2>&F){P n=a.n;for(size_t i=0;i<2;i++){if(a.e[13+i]<0||a.e[13+i]>512)throw std::runtime_error("inverse only valid for zero-step extension with nonnegative new powers");if(a.e[13+i]){P p;fmpz_mpoly_pow_ui(p.p,F[i].p,a.e[13+i],CX);fmpz_mpoly_mul(n.p,n.p,p.p,CX);}}return n;}
