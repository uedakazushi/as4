#include <flint/fmpz.h>
#include <omp.h>
#include <zlib.h>
#include <flint/fmpz_mpoly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static fmpz_mpoly_ctx_t CTX;
struct Pol { fmpz_mpoly_t p; Pol(){fmpz_mpoly_init(p,CTX);} Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);} Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);} ~Pol(){fmpz_mpoly_clear(p,CTX);} Pol& operator=(const Pol&a){fmpz_mpoly_set(p,a.p,CTX);return *this;} Pol&operator=(Pol&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;} };
using Col=std::unordered_map<uint32_t,Pol>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool nz(const Pol&a){return !fmpz_mpoly_is_zero(a.p,CTX);} bool one(const Pol&a){return fmpz_mpoly_is_one(a.p,CTX);}
Pol mul(const Pol&a,const Pol&b){Pol c;fmpz_mpoly_mul(c.p,a.p,b.p,CTX);return c;}
Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failed");return c;}
Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact division");return c;}
void primitive(Col&c){if(c.empty())return;Pol h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}
Pol column_content(const Col&c){Pol h;if(c.empty()){fmpz_mpoly_one(h.p,CTX);return h;}auto best=c.begin();for(auto i=c.begin();i!=c.end();++i)if(fmpz_mpoly_length(i->second.p,CTX)<fmpz_mpoly_length(best->second.p,CTX))best=i;h=best->second;for(auto&e:c){if(one(h))break;h=gcdp(h,e.second);}return h;}
int main(int argc,char**argv){try{
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B&&magic!=0x41533458)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f),m1=0,m2=0;if(magic==0x41533458){m1=r32(f);m2=r32(f);}if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={magic==0x41533458?m:m&255,magic==0x41533458?m1:(m>>8)&255,magic==0x41533458?m2:(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}


 uint32_t pc=ns,pr=0;for(uint32_t j=0;j<ns;j++)if(keys[j]==1199){pc=j;break;}if(pc==ns||!ids.count(4296085504ULL))throw std::runtime_error("benchmark pivot missing");pr=ids.at(4296085504ULL);Pol p=cols[pc]->at(pr);std::vector<const Pol*>samples;for(uint32_t j=0;j<ns&&samples.size()<40;j++)if(cols[j])for(auto&[r,a]:*cols[j]){if(fmpz_mpoly_length(a.p,CTX)>400){samples.push_back(&a);if(samples.size()>=40)break;}}
 double sparse=0,dense=0;uint32_t successes=0;for(auto a:samples){Pol old,newp;double t=seconds();fmpz_mpoly_mul(old.p,p.p,a->p,CTX);sparse+=seconds()-t;t=seconds();int ok=fmpz_mpoly_mul_dense(newp.p,p.p,a->p,CTX);dense+=seconds()-t;if(ok){if(!fmpz_mpoly_equal(old.p,newp.p,CTX))throw std::runtime_error("DENSE_MULTIPLICATION_COEFFICIENT_MISMATCH");successes++;}}
 std::ofstream out(argv[2]);out<<"{\"status\":\"PASS_REAL_TZERO_DENSE_MULTIPLICATION_ALL_COEFFICIENTS_EQUAL\",\"sample_pairs\":"<<samples.size()<<",\"dense_successes\":"<<successes<<",\"default_seconds\":"<<sparse<<",\"dense_seconds\":"<<dense<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_REAL_TZERO_DENSE_MULTIPLICATION_ALL_COEFFICIENTS_EQUAL pairs "<<samples.size()<<" dense_success "<<successes<<" default "<<sparse<<" dense "<<dense<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
