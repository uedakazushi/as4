#pragma once
#include "7967_complete_source_image_virtual_input.hpp"
#include <sys/resource.h>
uint64_t pw(uint64_t a,uint64_t n,uint64_t p){uint64_t r=1;while(n){if(n&1)r=r*a%p;a=a*a%p;n>>=1;}return r;}
struct Hash{EVP_MD_CTX*h=EVP_MD_CTX_new();Hash(){EVP_DigestInit_ex(h,EVP_sha256(),nullptr);}~Hash(){EVP_MD_CTX_free(h);}void add(uint32_t key,uint64_t value){EVP_DigestUpdate(h,&key,4);EVP_DigestUpdate(h,&value,8);}std::string done(uint64_t count){EVP_DigestUpdate(h,&count,8);unsigned char d[32];unsigned n;EVP_DigestFinal_ex(h,d,&n);std::string s;for(auto x:d){s+="0123456789abcdef"[x>>4];s+="0123456789abcdef"[x&15];}return s;}};
struct Row{std::array<Hash,2>h;std::array<uint64_t,2>inv{},count{};uint32_t first_actual_key;explicit Row(uint32_t k):first_actual_key(k){}};
static const uint64_t prime[2]={1000000007,1000000009},kv[2]={7,11},tv[2]={11,13};static std::array<std::vector<uint64_t>,2>kp,tp;static uint64_t sfv[2][21];static std::map<std::pair<size_t,int64_t>,uint64_t>cache[2];
uint64_t smallpow(std::vector<uint64_t>&v,uint64_t a,size_t n,uint64_t p){if(v.empty())v.push_back(1);while(v.size()<=n)v.push_back(v.back()*a%p);return v[n];}
uint64_t eval(const Pol&N,size_t point){uint64_t sum=0,p=prime[point];fmpz_t z;fmpz_init(z);for(long h=0;h<fmpz_mpoly_length(N.p,CTX);h++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,N.p,h,CTX);if(e[2])throw std::runtime_error("third coefficient variable");fmpz_mpoly_get_term_coeff_fmpz(z,N.p,h,CTX);uint64_t c=fmpz_fdiv_ui(z,p);c=c*smallpow(kp[point],kv[point],e[0],p)%p;c=c*smallpow(tp[point],tv[point],e[1],p)%p;sum=(sum+c)%p;}fmpz_clear(z);return sum;}
uint64_t spow(size_t point,size_t f,int64_t e){auto key=std::make_pair(f,e);auto it=cache[point].find(key);if(it!=cache[point].end())return it->second;if(e==INT64_MIN)throw std::runtime_error("power bound");uint64_t p=prime[point],a=sfv[point][f],v=e>=0?pw(a,e,p):pw(pw(a,p-2,p),-e,p);return cache[point].emplace(key,v).first->second;}
uint64_t value(const RatUnit&a,size_t point){uint64_t p=prime[point],d=fmpz_fdiv_ui(fmpq_denref(a.q),p);if(!d)throw std::runtime_error("unlucky QQ denominator at diagnostic prime");uint64_t v=eval(a.n,point)*fmpz_fdiv_ui(fmpq_numref(a.q),p)%p;v=v*pw(d,p-2,p)%p;for(size_t f=0;f<21;f++)if(a.e[f])v=v*spow(point,f,a.e[f])%p;return v;}

