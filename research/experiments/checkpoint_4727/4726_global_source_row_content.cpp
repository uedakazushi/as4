#include <flint/fmpz.h>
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
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}

 const char*names[3]={"s","q","u"};std::ofstream contents(std::string(argv[2])+"_contents.txt");size_t visited=0,nonconstant=0,nonmonomial=0,newpivots=0;
 for(size_t row=0;row<rows.size();row++){
  Pol h;bool first=true;
  std::vector<uint32_t>order;for(auto j:rows[row])if(j<ns)order.push_back(j);
  std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return fmpz_mpoly_length(cols[a]->at(row).p,CTX)<fmpz_mpoly_length(cols[b]->at(row).p,CTX);});
  for(auto j:order){if(first){h=cols[j]->at(row);first=false;}else h=gcdp(h,cols[j]->at(row));if(one(h))break;}
  if(!first&&fmpz_mpoly_total_degree_si(h.p,CTX)>0){nonconstant++;size_t len=fmpz_mpoly_length(h.p,CTX);if(len>1)nonmonomial++;char*ss=fmpz_mpoly_get_str_pretty(h.p,names,CTX);contents<<vkeys[row]<<"\t"<<ss;flint_free(ss);
   for(auto j:order){Pol q=divexact(cols[j]->at(row),h);if(fmpz_mpoly_length(q.p,CTX)==1){contents<<"\tpivot="<<keys[j];newpivots++;}}
   contents<<"\n";
  }
  visited++;if(visited%25==0)std::cout<<"SOURCE_ROW_CONTENT_PROGRESS "<<visited<<" nonconstant "<<nonconstant<<" nonmonomial "<<nonmonomial<<" monomial_quotients "<<newpivots<<" seconds "<<seconds()<<std::endl;
  if(seconds()>budget)throw std::runtime_error("row audit budget exhausted, no complete report");
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_EXACT_SOURCE_ONLY_ALL_ROW_GCD_DIAGNOSTIC_NOT_RANK_OR_MEMBERSHIP_PROOF\",\"source_columns\":"<<ns<<",\"visited_rows\":"<<visited<<",\"nonconstant_row_gcd\":"<<nonconstant<<",\"nonmonomial_row_gcd\":"<<nonmonomial<<",\"monomial_quotient_candidates\":"<<newpivots<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_ALL_SOURCE_ROW_GCD_DIAGNOSTIC "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
