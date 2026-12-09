#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>
#include <fstream>
#include <iostream>
#include <string>
#include <chrono>
#include <stdexcept>
#include <cstdint>
static fmpz_mpoly_ctx_t C;
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short32");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short64");return x;}
void readpol(std::istream&f,fmpz_mpoly_t p){fmpz_mpoly_zero(p,C);auto n=r32(f);fmpz_t c;fmpz_init(c);for(unsigned i=0;i<n;i++){auto ex=r32(f),len=r32(f);std::string s(len,0);f.read(s.data(),len);if(!f||fmpz_set_str(c,s.c_str(),10))throw std::runtime_error("coefficient");ulong e[3]={ex&255,(ex>>8)&255,(ex>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(p,c,e,C);}fmpz_clear(c);}
int main(int argc,char**argv){try{if(argc<3)return 2;auto st=std::chrono::steady_clock::now();std::ifstream a(argv[1],std::ios::binary),b(argv[2],std::ios::binary);for(unsigned i=0;i<4+302+2*300;i++)if(r32(a)!=r32(b))throw std::runtime_error("header or basis differs");fmpz_mpoly_ctx_init(C,3,ORD_LEX);fmpz_mpoly_t p,q;fmpz_mpoly_init(p,C);fmpz_mpoly_init(q,C);fmpz_t av[3],bv[3],x,y,scale;fmpz*ap[3];fmpz*bp[3];for(unsigned i=0;i<3;i++){fmpz_init(av[i]);fmpz_init(bv[i]);ap[i]=av[i];bp[i]=bv[i];}fmpz_init(x);fmpz_init(y);fmpz_init(scale);size_t entries=0;
for(unsigned j=0;j<302;j++){auto n=r32(a);if(n!=r32(b))throw std::runtime_error("row count");for(unsigned i=0;i<n;i++){if(r64(a)!=r64(b))throw std::runtime_error("row key");readpol(a,p);readpol(b,q);for(auto k:{1,-1,2,-2}){long s=(k+2)*(2*k+1)/k,qq=(k+2)*(k+2)*(k+2)/k;fmpz_set_si(av[0],s);fmpz_set_si(av[1],qq);fmpz_set_si(av[2],9);fmpz_set_si(bv[0],k);fmpz_set_si(bv[1],9);fmpz_zero(bv[2]);if(!fmpz_mpoly_evaluate_all_fmpz(x,p,ap,C)||!fmpz_mpoly_evaluate_all_fmpz(y,q,bp,C))throw std::runtime_error("evaluation");fmpz_pow_ui(scale,bv[0],32);fmpz_mul(x,x,scale);if(!fmpz_equal(x,y))throw std::runtime_error("exact control mismatch");}entries++;}if(j%50==0)std::cout<<"EXACT_SPECIALIZATION_CONTROL_COLUMN "<<j<<std::endl;}
if(a.peek()!=std::char_traits<char>::eof()||b.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing");std::cout<<"PASS_EXACT_INTEGER_SOURCE_SUBSTITUTION_CONTROLS_ALL494_ROWS_302_COLUMNS_4_INTEGER_K_VALUES entries "<<entries<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-st).count()<<std::endl;return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
