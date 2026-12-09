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


 struct Entry{uint32_t key;uint64_t row;uint64_t weight;slong terms;slong degree;flint_bitcnt_t bits;};std::vector<Entry>entries;std::vector<uint64_t>rowterms(rows.size(),0);
 for(auto&c:cols)if(c)for(auto&[r,a]:*c)rowterms[r]+=fmpz_mpoly_length(a.p,CTX);
 for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){uint64_t ct=0;for(auto&[r,a]:*cols[j])ct+=fmpz_mpoly_length(a.p,CTX);for(auto&[r,a]:*cols[j]){slong n=fmpz_mpoly_length(a.p,CTX);slong degree=fmpz_mpoly_total_degree_si(a.p,CTX);flint_bitcnt_t bits=0;for(slong k=0;k<n;k++){fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);bits=std::max(bits,fmpz_bits(tmp));}entries.push_back({keys[j],vkeys[r],(rowterms[r]-1)*(ct-1)*(uint64_t)n,n,degree,bits});}}
 auto show=[&](const char*label){for(size_t i=0;i<std::min((size_t)12,entries.size());i++){auto&a=entries[i];std::cout<<label<<" key "<<a.key<<" row "<<a.row<<" weight "<<a.weight<<" terms "<<a.terms<<" degree "<<a.degree<<" coefficient_bits "<<a.bits<<std::endl;}};
 std::sort(entries.begin(),entries.end(),[](const Entry&a,const Entry&b){return std::tie(a.weight,a.key,a.row)<std::tie(b.weight,b.key,b.row);});show("CURRENT_WEIGHT");std::sort(entries.begin(),entries.end(),[](const Entry&a,const Entry&b){return std::tie(a.degree,a.terms,a.bits,a.weight)<std::tie(b.degree,b.terms,b.bits,b.weight);});show("MINIMUM_DEGREE");std::sort(entries.begin(),entries.end(),[](const Entry&a,const Entry&b){return std::tie(a.terms,a.degree,a.bits,a.weight)<std::tie(b.terms,b.degree,b.bits,b.weight);});show("MINIMUM_TERMS");std::cout<<"COMPLETED_PIVOT_COMPLEXITY_PROFILE "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
