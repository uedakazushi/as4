#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <string>
#include <chrono>
#include <stdexcept>
#include <cstdint>
static fmpz_mpoly_ctx_t CTX;
struct Pol{fmpz_mpoly_t p;Pol(){fmpz_mpoly_init(p,CTX);}Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);}Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);}~Pol(){fmpz_mpoly_clear(p,CTX);}};
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short32");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short64");return x;}
int main(int argc,char**argv){try{if(argc<3)return 2;auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream in(argv[1],std::ios::binary);std::ofstream out(argv[2],std::ios::binary);auto w32=[&](uint32_t v){out.write((char*)&v,4);};auto w64=[&](uint64_t v){out.write((char*)&v,8);};auto magic=r32(in),ns=r32(in),nr=r32(in),nt=r32(in);if(magic!=0x41533447||ns!=300||nr!=494||nt!=2)throw std::runtime_error("header");w32(magic);w32(ns);w32(nr);w32(nt);for(unsigned i=0;i<ns+nt;i++)w32(r32(in));for(unsigned i=0;i<ns;i++)w64(r64(in));fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);Pol k,tau,k2,kk,twok1,p0,p1,tmp,basis,acc,term;fmpz_mpoly_gen(k.p,0,CTX);fmpz_mpoly_gen(tau.p,1,CTX);fmpz_mpoly_add_ui(k2.p,k.p,2,CTX);fmpz_mpoly_scalar_mul_ui(twok1.p,k.p,2,CTX);fmpz_mpoly_add_ui(twok1.p,twok1.p,1,CTX);std::unordered_map<uint32_t,Pol>cache;fmpz_t co;fmpz_init(co);size_t source_terms=0,output_terms=0,zero_entries=0;unsigned maxab=0;
for(unsigned col=0;col<ns+nt;col++){unsigned count=r32(in);w32(count);for(unsigned row=0;row<count;row++){w64(r64(in));unsigned n=r32(in);fmpz_mpoly_zero(acc.p,CTX);for(unsigned j=0;j<n;j++){unsigned packed=r32(in),len=r32(in);std::string s(len,0);in.read(s.data(),len);if(!in||fmpz_set_str(co,s.c_str(),10))throw std::runtime_error("coefficient");unsigned a=packed&255,b=(packed>>8)&255,c=(packed>>16)&255;if(packed>>24||a+b>32)throw std::runtime_error("global k^32 clearing bound");maxab=std::max(maxab,a+b);source_terms++;
if(!cache.count(packed)){Pol z;fmpz_mpoly_pow_ui(p0.p,k2.p,a+3*b,CTX);fmpz_mpoly_pow_ui(p1.p,twok1.p,a,CTX);fmpz_mpoly_mul(tmp.p,p0.p,p1.p,CTX);fmpz_mpoly_pow_ui(p0.p,k.p,32-a-b,CTX);fmpz_mpoly_mul(p1.p,tmp.p,p0.p,CTX);fmpz_mpoly_pow_ui(p0.p,tau.p,c,CTX);fmpz_mpoly_mul(z.p,p1.p,p0.p,CTX);cache.emplace(packed,std::move(z));}fmpz_mpoly_scalar_mul_fmpz(term.p,cache.at(packed).p,co,CTX);fmpz_mpoly_add(acc.p,acc.p,term.p,CTX);}
slong length=fmpz_mpoly_length(acc.p,CTX);w32(length);output_terms+=length;if(!length)zero_entries++;for(slong j=0;j<length;j++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,acc.p,j,CTX);if(ex[0]>255||ex[1]>255||ex[2])throw std::runtime_error("new exponent");w32(ex[0]|(ex[1]<<8));fmpz_mpoly_get_term_coeff_fmpz(co,acc.p,j,CTX);char*ptr=fmpz_get_str(nullptr,10,co);std::string s(ptr);flint_free(ptr);w32(s.size());out.write(s.data(),s.size());}}
if(col%25==0)std::cout<<"EXACT_DOUBLE_SPECIALIZATION_COLUMN "<<col<<" out_terms "<<output_terms<<" seconds "<<elapsed()<<std::endl;}
if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing input");out.close();if(!out)throw std::runtime_error("output");std::cout<<"PASS_ALL494_ROWS_EXACT_COEFFICIENT_SUBSTITUTION s=(k+2)(2k+1)/k,q=(k+2)^3/k,u=tau; COMMON_GLOBAL_CLEARING k^32 max_a_plus_b "<<maxab<<" input_terms "<<source_terms<<" output_terms "<<output_terms<<" zero_entries "<<zero_entries<<" seconds "<<elapsed()<<std::endl;return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
