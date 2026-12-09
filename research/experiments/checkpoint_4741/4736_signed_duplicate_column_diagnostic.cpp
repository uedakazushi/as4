#include <flint/fmpz.h>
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
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B&&magic!=0x41533458)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f),m1=0,m2=0;if(magic==0x41533458){m1=r32(f);m2=r32(f);}if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={magic==0x41533458?m:m&255,magic==0x41533458?m1:(m>>8)&255,magic==0x41533458?m2:(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}


 if(nt)throw std::runtime_error("source-only diagnostic requires nt0");
 const ulong prime=1000000007;std::unordered_map<uint64_t,std::vector<uint32_t>>buckets;std::vector<int>signs(ns,1);std::vector<std::tuple<uint32_t,uint32_t,int>>duplicates;uint64_t totalterms=0,droppedterms=0;size_t distinct=0,zeros=0,rejections=0;
 auto mix=[](uint64_t&h,uint64_t a){h^=a;h*=1099511628211ULL;};
 for(uint32_t j=0;j<ns;j++){
  Col&c=*cols[j];if(c.empty()){zeros++;continue;}std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,a]:c)order.emplace_back(vkeys[r],r);std::sort(order.begin(),order.end());fmpz_mpoly_get_term_coeff_fmpz(tmp,c.at(order[0].second).p,0,CTX);int sign=fmpz_sgn(tmp)<0?-1:1;signs[j]=sign;uint64_t h=1469598103934665603ULL,terms=0;mix(h,order.size());
  for(auto [rk,r]:order){Pol&a=c.at(r);slong n=fmpz_mpoly_length(a.p,CTX);terms+=n;mix(h,rk);mix(h,n);
   for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);ulong coefficient=fmpz_fdiv_ui(tmp,prime);if(sign<0&&coefficient)coefficient=prime-coefficient;mix(h,e[0]);mix(h,e[1]);mix(h,e[2]);mix(h,coefficient);}
  }
  totalterms+=terms;bool found=false;
  for(auto rep:buckets[h]){Col&b=*cols[rep];bool equal=c.size()==b.size();Pol negative;
   if(equal)for(auto&[r,a]:c){auto it=b.find(r);if(it==b.end()){equal=false;break;}if(sign==signs[rep]){if(!fmpz_mpoly_equal(a.p,it->second.p,CTX)){equal=false;break;}}else{fmpz_mpoly_neg(negative.p,it->second.p,CTX);if(!fmpz_mpoly_equal(a.p,negative.p,CTX)){equal=false;break;}}}
   if(equal){duplicates.emplace_back(keys[j],keys[rep],sign*signs[rep]);droppedterms+=terms;found=true;break;}rejections++;
  }
  if(!found){buckets[h].push_back(j);distinct++;}
  if(j%50==0)std::cout<<"SIGNED_COLUMN_EXACT_DUPLICATE_PROGRESS "<<j<<" unique "<<distinct<<" duplicates "<<duplicates.size()<<" seconds "<<seconds()<<std::endl;
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_EXACT_SIGNED_DUPLICATE_SOURCE_DIAGNOSTIC_NO_FULL_RANK_ASSERTION\",\"initial_source_columns\":"<<ns<<",\"zero_columns\":"<<zeros<<",\"distinct_columns\":"<<distinct<<",\"exact_signed_duplicate_columns\":"<<duplicates.size()<<",\"rejected_modular_hash_matches\":"<<rejections<<",\"initial_terms\":"<<totalterms<<",\"duplicate_terms\":"<<droppedterms<<",\"duplicates\":[";for(size_t i=0;i<duplicates.size();i++){auto [a,b,sg]=duplicates[i];report<<(i?",":"")<<"["<<a<<","<<b<<","<<sg<<"]";}report<<"],\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_SIGNED_DUPLICATE_COLUMN_DIAGNOSTIC "<<distinct<<" "<<duplicates.size()<<" "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
