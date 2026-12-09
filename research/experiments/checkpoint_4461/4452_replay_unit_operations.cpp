// Exact source module surjectivity over QQ[q,1/D]. Only D-unit pivots are allowed.
// All row pivots are required; zero target columns never trigger completion.
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpq_poly.h>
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
void to_univar(fmpz_poly_t out,const Pol&a){fmpz_poly_zero(out);fmpz_t c;fmpz_init(c);for(slong j=0;j<fmpz_mpoly_length(a.p,CTX);j++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,a.p,j,CTX);if(ex[1]||ex[2])throw std::runtime_error("not univariate");fmpz_mpoly_get_term_coeff_fmpz(c,a.p,j,CTX);fmpz_poly_set_coeff_fmpz(out,ex[0],c);}fmpz_clear(c);}
Pol from_univar(const fmpz_poly_t a){Pol out;fmpz_t c;fmpz_init(c);for(slong j=0;j<fmpz_poly_length(a);j++){fmpz_poly_get_coeff_fmpz(c,a,j);if(!fmpz_is_zero(c)){ulong ex[3]={ulong(j),0,0};fmpz_mpoly_set_coeff_fmpz_ui(out.p,c,ex,CTX);}}fmpz_clear(c);return out;}
Col combine(const Col&A,const Pol&s,const Col&B,const Pol&t){Col out;for(auto&[r,a]:A){Pol z=mul(s,a);if(nz(z))out.emplace(r,std::move(z));}for(auto&[r,b]:B){Pol p=mul(t,b);auto it=out.find(r);if(it==out.end()){if(nz(p))out.emplace(r,std::move(p));}else{fmpz_mpoly_add(it->second.p,it->second.p,p.p,CTX);if(!nz(it->second))out.erase(it);}}return out;}

std::pair<Pol,Pol> quotient_step(const Pol&a,const Pol&b){fmpz_poly_t az,bz,qz,rz;fmpz_poly_init(az);fmpz_poly_init(bz);fmpz_poly_init(qz);fmpz_poly_init(rz);to_univar(az,a);to_univar(bz,b);fmpq_poly_t aq,bq,qq,rr;fmpq_poly_init(aq);fmpq_poly_init(bq);fmpq_poly_init(qq);fmpq_poly_init(rr);fmpq_poly_set_fmpz_poly(aq,az);fmpq_poly_set_fmpz_poly(bq,bz);fmpq_poly_divrem(qq,rr,aq,bq);if(fmpq_poly_is_zero(qq))throw std::runtime_error("zero Euclidean quotient");fmpz_t den;fmpz_init(den);fmpq_poly_get_denominator(den,qq);fmpq_poly_get_numerator(qz,qq);Pol d,q;fmpz_mpoly_set_fmpz(d.p,den,CTX);q=from_univar(qz);Pol check=mul(d,a),product=mul(q,b);fmpz_mpoly_sub(check.p,check.p,product.p,CTX);if(nz(check)&&fmpz_mpoly_total_degree_si(check.p,CTX)>=fmpz_mpoly_total_degree_si(b.p,CTX))throw std::runtime_error("Euclidean degree did not decrease");fmpz_poly_clear(az);fmpz_poly_clear(bz);fmpz_poly_clear(qz);fmpz_poly_clear(rz);fmpq_poly_clear(aq);fmpq_poly_clear(bq);fmpq_poly_clear(qq);fmpq_poly_clear(rr);fmpz_clear(den);return {d,q};}

int main(int argc,char**argv){try{
 if(argc<5)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),input_nt=r32(f),nt=0;fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+input_nt;j++){uint32_t keyread=r32(f);if(j<ns)keys.push_back(keyread);uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(m>>8)throw std::runtime_error("expected univariate exponent");if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)&&j<ns){c->emplace(row,std::move(a));rows[row].insert(j);}}if(j<ns)cols.push_back(std::move(c));}
 ALLOWED=std::make_unique<Pol>();const char*names[]={"q","unused1","unused2"};if(fmpz_mpoly_set_str_pretty(ALLOWED->p,"q*(q+1)*(q+25)*(9*q+1)",names,CTX))throw std::runtime_error("localization parse");if(fmpz_mpoly_total_degree_si(ALLOWED->p,CTX)!=4)throw std::runtime_error("localization degree");
 for(auto&c:cols)primitive(*c);std::cout<<"EXACT_QQ_LOCALIZED_D_LOADED "<<ns<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="REPLAY_PREFIX_COMPLETE_NOT_NECESSITY";std::ifstream prescribed(argv[4]);uint32_t discoveryprime=0,totalsteps=ns;bool adaptive=false;uint32_t euclidean_operations=0;std::unordered_map<uint32_t,uint32_t>sourcepos;for(uint32_t j=0;j<ns;j++)sourcepos[keys[j]]=j;
 while(seconds()<budget){
  std::string op;if(!(prescribed>>op)){reason="EXACT_OPERATION_TRANSCRIPT_COMPLETE";break;}
  uint32_t pc=0,pr=0;
  if(op=="E"){
   uint32_t ka,kb;uint64_t rk;if(!(prescribed>>ka>>kb>>rk))throw std::runtime_error("short E operation");auto ca=sourcepos.at(ka),cb=sourcepos.at(kb);pr=ids.at(rk);
   if(ca==cb||!cols[ca]||!cols[cb]||!cols[ca]->count(pr)||!cols[cb]->count(pr))throw std::runtime_error("invalid E source or row");
   Pol a=cols[ca]->at(pr),b=cols[cb]->at(pr);auto dq=quotient_step(a,b);
   if(!allowed_unit(dq.first)||fmpz_mpoly_total_degree_si(dq.first.p,CTX)!=0)throw std::runtime_error("Euclidean scalar is not a QQ unit");
   Pol minusq=dq.second;fmpz_mpoly_neg(minusq.p,minusq.p,CTX);Col next=combine(*cols[ca],dq.first,*cols[cb],minusq);
   for(auto&[rr,v]:*cols[ca])rows[rr].erase(ca);*cols[ca]=std::move(next);primitive(*cols[ca]);for(auto&[rr,v]:*cols[ca])rows[rr].insert(ca);euclidean_operations++;continue;
  }
  if(op!="P")throw std::runtime_error("unknown operation");uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short P operation");pc=sourcepos.at(sk);pr=ids.at(rk);
  if(!cols[pc]||!cols[pc]->count(pr)||!nz(cols[pc]->at(pr)))throw std::runtime_error("prescribed QQ pivot vanished");Col&pivot=*cols[pc];Pol p=pivot.at(pr);if(!allowed_unit(p))throw std::runtime_error("pivot is not a D-unit");auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);
  }
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();bool all=pivots.size()==rows.size();if(all){reason="ALL_SOURCE_ROWS_SPLIT_BY_EXACT_D_UNIT_PIVOTS";break;}
  if(pivots.size()%25==0){long degree=0;size_t terms=0;std::cout<<"EXACT_QQ_LOCALIZED_D_PIVOTS "<<pivots.size()<<" targets";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){degree=std::max(degree,(long)fmpz_mpoly_total_degree_si(a.p,CTX));terms+=fmpz_mpoly_length(a.p,CTX);}}std::cout<<" degree "<<degree<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;if(degree>100||terms>2000000){reason="SIZE_LIMIT_INCONCLUSIVE";break;}}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<discoveryprime<<" "<<pivots.size()<<"\n";for(auto[c,r]:pivots)seq<<c<<" "<<r<<"\n";
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(nt);
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(a.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("exponent overflow");w32(e[0]|(e[1]<<8)|(e[2]<<16));fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());state.write(coeff.data(),coeff.size());}}}
 std::cout<<"EXACT_QQ_LOCALIZED_D_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++)std::cout<<" "<<cols[j]->size();std::cout<<" seconds "<<seconds()<<std::endl;std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"euclidean_operations\":"<<euclidean_operations<<",\"initial_rows\":"<<rows.size()<<",\"source_columns\":"<<ns<<",\"status\":\""<<reason<<"\",\"exact_QQ_pivots\":"<<pivots.size()<<",\"seconds\":"<<seconds()<<",\"target_rows\":[";for(uint32_t j=ns;j<cols.size();j++)report<<(j==ns?"":",")<<cols[j]->size();report<<"]}\n";return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
