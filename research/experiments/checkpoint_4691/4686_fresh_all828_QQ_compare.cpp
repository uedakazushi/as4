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
void primitive(Col&c){if(c.empty())return;Pol h;fmpz_mpoly_term_content(h.p,c.begin()->second.p,CTX);for(auto&[r,a]:c){if(one(h))break;Pol m;fmpz_mpoly_term_content(m.p,a.p,CTX);h=gcdp(h,m);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}
int main(int argc,char**argv){try{
 if(argc<5)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}
 for(auto&c:cols)primitive(*c);std::cout<<"EXACT_QQ_LAURENT_MONOMIAL_LOADED "<<ns<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="REPLAY_PREFIX_COMPLETE_NOT_NECESSITY";std::ifstream prescribed(argv[4]);uint32_t discoveryprime,totalsteps;prescribed>>discoveryprime>>totalsteps;std::unordered_map<uint32_t,uint32_t>sourcepos;for(uint32_t j=0;j<ns;j++)sourcepos[keys[j]]=j;
 while(seconds()<budget){if(pivots.size()>=totalsteps)break;uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short pivot sequence");uint32_t pc=sourcepos.at(sk),pr=ids.at(rk);if(!cols[pc]||!cols[pc]->count(pr)||!nz(cols[pc]->at(pr)))throw std::runtime_error("prescribed QQ pivot vanished");Col&pivot=*cols[pc];Pol p=pivot.at(pr);if(fmpz_mpoly_length(p.p,CTX)!=1)throw std::runtime_error("QQ proposed monomial pivot has multiple terms");auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);
  }
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();bool all=true;for(uint32_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all){reason="ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP";break;}
  if(pivots.size()%25==0){long degree=0;size_t terms=0;std::cout<<"EXACT_QQ_LAURENT_MONOMIAL_PIVOTS "<<pivots.size()<<" targets";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){degree=std::max(degree,(long)fmpz_mpoly_total_degree_si(a.p,CTX));terms+=fmpz_mpoly_length(a.p,CTX);}}std::cout<<" degree "<<degree<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;if(degree>100||terms>2000000){reason="SIZE_LIMIT_INCONCLUSIVE";break;}}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }

 if(argc<6)throw std::runtime_error("reference state argument required");
 if(pivots.size()!=totalsteps||totalsteps!=828)throw std::runtime_error("all828 pivots not replayed");
 std::unordered_map<uint32_t,uint32_t> positions;uint32_t active=0;
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){positions[keys[j]]=j;if(j<ns)active++;}
 std::ifstream ref(argv[5],std::ios::binary);if(!ref)throw std::runtime_error("missing reference");
 uint32_t rm=r32(ref),unused=r32(ref),rns=r32(ref),rnt=r32(ref);
 if(rm!=0x4153344B||unused||rns!=active||rnt!=nt||rns!=837||rnt!=2)throw std::runtime_error("reference header mismatch");
 std::unordered_set<uint32_t> seen;std::unordered_set<uint64_t> residualrows;
 for(uint32_t k=0;k<rns+rnt;k++){
  uint32_t key=r32(ref),count=r32(ref);if(!positions.count(key)||!seen.insert(key).second)throw std::runtime_error("reference source key mismatch");
  Col& actual=*cols[positions.at(key)];if(count!=actual.size())throw std::runtime_error("reference row count mismatch");std::unordered_set<uint64_t> seenrows;
  for(uint32_t j=0;j<count;j++){
   uint64_t rowkey=r64(ref);uint32_t nn=r32(ref);if(!ids.count(rowkey)||!seenrows.insert(rowkey).second)throw std::runtime_error("reference row key mismatch");
   uint32_t row=ids.at(rowkey);auto it=actual.find(row);if(it==actual.end())throw std::runtime_error("missing actual row");Pol expected;
   for(uint32_t a=0;a<nn;a++){
    uint32_t packed=r32(ref),len=r32(ref);if(packed>>24)throw std::runtime_error("reference exponent overflow");std::string coeff(len,0);ref.read(coeff.data(),len);if(!ref||fmpz_set_str(tmp,coeff.c_str(),10))throw std::runtime_error("reference coefficient invalid");ulong e[3]={packed&255,(packed>>8)&255,(packed>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(expected.p,tmp,e,CTX);
   }
   if((uint32_t)fmpz_mpoly_length(expected.p,CTX)!=nn||!fmpz_mpoly_equal(expected.p,it->second.p,CTX))throw std::runtime_error("fresh exact QQ residual coefficient mismatch");residualrows.insert(rowkey);
  }
  if(k%50==0)std::cout<<"FRESH_ALL828_QQ_EXACT_REFERENCE_COLUMN_PASS "<<k<<" "<<seconds()<<std::endl;
 }
 if(ref.peek()!=std::char_traits<char>::eof()||seen.size()!=positions.size()||residualrows.size()!=494)throw std::runtime_error("reference incomplete");
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"PASS_FRESH_ALL828_QQ_PREFIX_EQUALS_REFERENCE_ALL837_SOURCES_AND_TWO_TARGETS\",\"initial_sources\":"<<ns<<",\"exact_QQ_monomial_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active<<",\"targets\":"<<nt<<",\"residual_rows\":"<<residualrows.size()<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"PASS_FRESH_ALL828_QQ_PREFIX_LITERAL_ALL_RESIDUAL_SOURCES_AND_TARGETS "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
