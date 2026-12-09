// Exact elimination over QQ[q,1/(q*(q^2-1)*(2*q-1))] only.
// Column contents and arbitrary pivots do not certify any fixed closed q.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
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
#include <queue>
#include <functional>

struct Pol { fmpz_poly_t p; Pol(){fmpz_poly_init(p);} Pol(const Pol&a){fmpz_poly_init(p);fmpz_poly_set(p,a.p);} Pol(Pol&&a)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,a.p);} ~Pol(){fmpz_poly_clear(p);} Pol& operator=(const Pol&a){fmpz_poly_set(p,a.p);return *this;} Pol&operator=(Pol&&a)noexcept{fmpz_poly_swap(p,a.p);return *this;} };
using Col=std::unordered_map<uint32_t,Pol>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool nz(const Pol&a){return !fmpz_poly_is_zero(a.p);} bool one(const Pol&a){return fmpz_poly_is_one(a.p);}
Pol mul(const Pol&a,const Pol&b){Pol c;fmpz_poly_mul(c.p,a.p,b.p);return c;}
Pol gcdp(const Pol&a,const Pol&b){Pol c;fmpz_poly_gcd(c.p,a.p,b.p);return c;}
Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_poly_divides(c.p,a.p,b.p))throw std::runtime_error("nonexact division");return c;}
static std::unique_ptr<Pol> allowed_D;
Pol badpart(const Pol&a){Pol h=a;while(fmpz_poly_degree(h.p)>0){Pol g=gcdp(h,*allowed_D);if(fmpz_poly_degree(g.p)==0)break;h=divexact(h,g);}if(fmpz_poly_degree(h.p)==0)fmpz_poly_one(h.p);return h;}
bool unit(const Pol&a){return one(badpart(a));}
void primitive(Col&c){if(c.empty())return;
 fmpz_t content,tmp;fmpz_init(content);fmpz_init(tmp);fmpz_zero(content);
 for(auto&[r,a]:c){fmpz_poly_content(tmp,a.p);fmpz_gcd(content,content,tmp);if(fmpz_is_one(content))break;}
 if(!fmpz_is_one(content))for(auto&[r,a]:c)fmpz_poly_scalar_divexact_fmpz(a.p,a.p,content);
 fmpz_clear(content);fmpz_clear(tmp);
 for(int which=0;which<4;which++){Pol factor,quotient;fmpz_poly_set_coeff_si(factor.p,1,which==3?2:1);fmpz_poly_set_coeff_si(factor.p,0,which==0?0:which==2?1:-1);
 while(fmpz_poly_divides(quotient.p,c.begin()->second.p,factor.p)){
  bool all=true;for(auto&[r,a]:c)if(!fmpz_poly_divides(quotient.p,a.p,factor.p)){all=false;break;}if(!all)break;
  for(auto&[r,a]:c){if(!fmpz_poly_divides(quotient.p,a.p,factor.p))throw std::runtime_error("linear normalization nonexact");fmpz_poly_swap(a.p,quotient.p);}
 }
 }
}

int main(int argc,char**argv){try{
 if(argc<5)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);allowed_D=std::make_unique<Pol>();fmpz_poly_set_coeff_si(allowed_D->p,1,1);fmpz_poly_set_coeff_si(allowed_D->p,2,-2);fmpz_poly_set_coeff_si(allowed_D->p,3,-1);fmpz_poly_set_coeff_si(allowed_D->p,4,2);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(m>>8)throw std::runtime_error("expected univariate exponent");if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}fmpz_poly_set_coeff_fmpz(a.p,m&255,tmp);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}
 for(auto&c:cols)primitive(*c);std::cout<<"EXACT_LOCALIZED_QQ_LINEAR_FACTOR_HEAP_LOADED "<<ns<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="REPLAY_PREFIX_COMPLETE_NOT_NECESSITY";std::ifstream prescribed(argv[4]);uint32_t discoveryprime=0,totalsteps=ns;bool adaptive=std::string(argv[4])=="--discover";if(!adaptive)prescribed>>discoveryprime>>totalsteps;std::unordered_map<uint32_t,uint32_t>sourcepos;for(uint32_t j=0;j<ns;j++)sourcepos[keys[j]]=j;
 using Item=std::tuple<uint64_t,slong,slong,uint32_t,uint64_t,uint64_t>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> heap;std::vector<uint64_t>version(cols.size(),0);int phase=0;
 auto offer=[&](uint32_t j){if(j>=ns||!cols[j]||cols[j]->empty())return;bool found=false;Item best;
 for(auto&[r,v]:*cols[j]){slong degree=fmpz_poly_degree(v.p);if(phase==0&&degree!=0)continue;if(phase==1&&!unit(v))continue;uint64_t cost=uint64_t(cols[j]->size()-1)*uint64_t(rows[r].size()-1);Item item={cost,degree,fmpz_poly_length(v.p),j,vkeys[r],version[j]};if(!found||item<best){found=true;best=item;}}if(found)heap.push(best);};
 if(adaptive)for(uint32_t j=0;j<ns;j++)offer(j);
 while(seconds()<budget){if(pivots.size()>=totalsteps)break;uint32_t pc=0,pr=0;bool picked=false;
  if(adaptive){while(true){while(!heap.empty()){auto item=heap.top();heap.pop();pc=std::get<3>(item);if(std::get<5>(item)!=version[pc]||!cols[pc])continue;pr=ids.at(std::get<4>(item));if(!cols[pc]->count(pr))continue;picked=true;break;}if(picked||phase==1)break;phase=1;for(uint32_t j=0;j<ns;j++)offer(j);}}
  else{uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short pivot sequence");pc=sourcepos.at(sk);pr=ids.at(rk);picked=true;}
  if(!picked){reason="NO_SOURCE_PIVOT_TARGETS_REMAIN_UNPROVED";break;}
  if(!cols[pc]||!cols[pc]->count(pr)||!nz(cols[pc]->at(pr)))throw std::runtime_error("prescribed QQ pivot vanished");Col&pivot=*cols[pc];Pol p=pivot.at(pr);if(!unit(p))throw std::runtime_error("nonunit pivot");auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_poly_neg(b.p,b.p);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_poly_sub(it->second.p,it->second.p,b.p);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);version[j]++;if(adaptive)offer(j);
  }
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();version[pc]++;bool all=true;for(uint32_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all){reason="ALL_TARGETS_ZERO_EXACT_QQ_LOCALIZED_D_MEMBERSHIP";break;}
  if(pivots.size()%25==0){long degree=0;size_t terms=0;std::cout<<"EXACT_LOCALIZED_QQ_LINEAR_FACTOR_HEAP_PIVOTS "<<pivots.size()<<" targets";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){degree=std::max(degree,(long)fmpz_poly_degree(a.p));terms+=fmpz_poly_length(a.p);}}std::cout<<" degree "<<degree<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;if(degree>100||terms>2000000){reason="SIZE_LIMIT_INCONCLUSIVE";break;}}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<discoveryprime<<" "<<pivots.size()<<"\n";for(auto[c,r]:pivots)seq<<c<<" "<<r<<"\n";
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(nt);
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=0;for(slong k=0;k<fmpz_poly_length(a.p);k++)if(!fmpz_is_zero(fmpz_poly_get_coeff_ptr(a.p,k)))n++;w32(n);for(slong k=0;k<fmpz_poly_length(a.p);k++){fmpz_poly_get_coeff_fmpz(tmp,a.p,k);if(fmpz_is_zero(tmp))continue;if(k>=256)throw std::runtime_error("exponent overflow");w32(k);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());state.write(coeff.data(),coeff.size());}}}
 std::cout<<"EXACT_LOCALIZED_QQ_LINEAR_FACTOR_HEAP_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++)std::cout<<" "<<cols[j]->size();std::cout<<" seconds "<<seconds()<<std::endl;std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\""<<reason<<"\",\"exact_QQ_pivots\":"<<pivots.size()<<",\"seconds\":"<<seconds()<<",\"target_rows\":[";for(uint32_t j=ns;j<cols.size();j++)report<<(j==ns?"":",")<<cols[j]->size();report<<"]}\n";return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
