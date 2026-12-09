// Exact elimination over QQ(q) only: every nonzero polynomial is inverted.
// Column contents and arbitrary pivots do not certify any fixed closed q.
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
static std::unique_ptr<Pol>ALLOWED;
bool allowed_unit(const Pol&a){if(!nz(a))return false;if(fmpz_mpoly_total_degree_si(a.p,CTX)==0)return true;Pol t;fmpz_mpoly_term_content(t.p,a.p,CTX);Pol rest=divexact(a,t);while(fmpz_mpoly_total_degree_si(rest.p,CTX)>0){Pol g=gcdp(rest,*ALLOWED);if(fmpz_mpoly_total_degree_si(g.p,CTX)<=0)return false;rest=divexact(rest,g);}return true;}
void primitive(Col&c){if(c.empty())return;Pol h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}Pol term;fmpz_mpoly_term_content(term.p,h.p,CTX);Pol unit=term,rest=divexact(h,term);while(fmpz_mpoly_total_degree_si(rest.p,CTX)>0){Pol g=gcdp(rest,*ALLOWED);if(fmpz_mpoly_total_degree_si(g.p,CTX)<=0)break;unit=mul(unit,g);rest=divexact(rest,g);}if(!one(unit))for(auto&[r,a]:c)a=divexact(a,unit);}

int main(int argc,char**argv){try{
 if(argc<5)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(m>>8)throw std::runtime_error("expected univariate exponent");if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}
 ALLOWED=std::make_unique<Pol>();const char*names[]={"q","unused1","unused2"};if(fmpz_mpoly_set_str_pretty(ALLOWED->p,"q*(q+1)*(q+25)*(9*q+1)",names,CTX))throw std::runtime_error("localization parse");if(fmpz_mpoly_total_degree_si(ALLOWED->p,CTX)!=4)throw std::runtime_error("localization degree");
 for(auto&c:cols)primitive(*c);std::cout<<"EXACT_QQ_LOCALIZED_D_LOADED "<<ns<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="REPLAY_PREFIX_COMPLETE_NOT_NECESSITY";std::ifstream prescribed(argv[4]);uint32_t discoveryprime=0,totalsteps=ns;bool adaptive=std::string(argv[4])=="--discover";if(!adaptive)prescribed>>discoveryprime>>totalsteps;std::unordered_map<uint32_t,uint32_t>sourcepos;for(uint32_t j=0;j<ns;j++)sourcepos[keys[j]]=j;
 while(seconds()<budget){if(pivots.size()>=totalsteps)break;uint32_t pc=0,pr=0;bool picked=false;
  if(adaptive){std::tuple<int,uint64_t,slong,slong,uint32_t,uint64_t>best;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,v]:*cols[j]){slong degree=fmpz_mpoly_total_degree_si(v.p,CTX);if(degree&&picked&&std::get<0>(best)==0)continue;if(!allowed_unit(v))continue;slong terms=fmpz_mpoly_length(v.p,CTX);uint64_t cost=uint64_t(cols[j]->size()-1)*uint64_t(rows[r].size()-1);auto score=std::make_tuple(degree==0?0:1,cost,degree,terms,keys[j],vkeys[r]);if(!picked||score<best){picked=true;best=score;pc=j;pr=r;}}}
  else{uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short pivot sequence");pc=sourcepos.at(sk);pr=ids.at(rk);picked=true;}
  if(!picked){reason="NO_D_UNIT_PIVOT_TARGETS_REMAIN_UNPROVED";break;}
  if(!cols[pc]||!cols[pc]->count(pr)||!nz(cols[pc]->at(pr)))throw std::runtime_error("prescribed QQ pivot vanished");Col&pivot=*cols[pc];Pol p=pivot.at(pr);if(!allowed_unit(p))throw std::runtime_error("pivot is not a D-unit");auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);
  }
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();bool all=true;for(uint32_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all){reason="ALL_TARGETS_ZERO_EXACT_QQ_D_LOCALIZED_MEMBERSHIP";break;}
  if(pivots.size()%25==0){long degree=0;size_t terms=0;std::cout<<"EXACT_QQ_LOCALIZED_D_PIVOTS "<<pivots.size()<<" targets";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){degree=std::max(degree,(long)fmpz_mpoly_total_degree_si(a.p,CTX));terms+=fmpz_mpoly_length(a.p,CTX);}}std::cout<<" degree "<<degree<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;if(degree>100||terms>2000000){reason="SIZE_LIMIT_INCONCLUSIVE";break;}}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<discoveryprime<<" "<<pivots.size()<<"\n";for(auto[c,r]:pivots)seq<<c<<" "<<r<<"\n";
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(nt);
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(a.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("exponent overflow");w32(e[0]|(e[1]<<8)|(e[2]<<16));fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());state.write(coeff.data(),coeff.size());}}}
 std::cout<<"EXACT_QQ_LOCALIZED_D_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++)std::cout<<" "<<cols[j]->size();std::cout<<" seconds "<<seconds()<<std::endl;std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\""<<reason<<"\",\"exact_QQ_pivots\":"<<pivots.size()<<",\"seconds\":"<<seconds()<<",\"target_rows\":[";for(uint32_t j=ns;j<cols.size();j++)report<<(j==ns?"":",")<<cols[j]->size();report<<"]}\n";return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
