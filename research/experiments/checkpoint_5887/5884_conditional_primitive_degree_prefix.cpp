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

#include <flint/fmpq.h>
struct Scale{fmpq_t c;long ex[3]={0,0,0};Scale(){fmpq_init(c);fmpq_one(c);}~Scale(){fmpq_clear(c);}};
void scaleop(Scale&sc,const Pol&p,int sign){if(fmpz_mpoly_length(p.p,CTX)!=1)throw std::runtime_error("target scale is not monomial");fmpz_t c;fmpz_init(c);fmpz_mpoly_get_term_coeff_fmpz(c,p.p,0,CTX);fmpq_t q;fmpq_init(q);fmpq_set_fmpz(q,c);if(sign>0)fmpq_mul(sc.c,sc.c,q);else fmpq_div(sc.c,sc.c,q);ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,p.p,0,CTX);for(int j=0;j<3;j++)sc.ex[j]+=sign*(long)ex[j];fmpq_clear(q);fmpz_clear(c);}
int main(int argc,char**argv){try{
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f);if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}

 std::vector<std::unique_ptr<Scale>>scales;for(uint32_t j=0;j<nt;j++)scales.push_back(std::make_unique<Scale>());
 auto normalize=[&](Col&c,uint32_t j){if(c.empty())return;Pol h;if(j<ns){h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}}else{fmpz_mpoly_term_content(h.p,c.begin()->second.p,CTX);for(auto&[r,a]:c){if(one(h))break;Pol m;fmpz_mpoly_term_content(m.p,a.p,CTX);h=gcdp(h,m);}}if(!one(h)){for(auto&[r,a]:c)a=divexact(a,h);if(j>=ns)scaleop(*scales[j-ns],h,-1);}};
 for(uint32_t j=0;j<cols.size();j++)normalize(*cols[j],j);std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="NO_MONOMIAL_PIVOT";unsigned gcdrounds=0;size_t totalterms=0;long maxdegree=0;
 while(seconds()<budget){uint32_t pc=UINT32_MAX,pr=UINT32_MAX;uint64_t best=UINT64_MAX;
 for(uint32_t j=0;j<ns;j++)if(cols[j]){long cd=0;for(auto&[rr,pp]:*cols[j])cd=std::max(cd,(long)fmpz_mpoly_total_degree_si(pp.p,CTX));for(auto&[r,a]:*cols[j])if(fmpz_mpoly_length(a.p,CTX)==1){uint64_t cost=((uint64_t)cd<<48)+((uint64_t)fmpz_mpoly_total_degree_si(a.p,CTX)<<40)+(uint64_t)(rows[r].size()+1)*(cols[j]->size()+1);if(cost<best){best=cost;pc=j;pr=r;}}}
 if(pc==UINT32_MAX){if(gcdrounds++>=2)break;unsigned changed=0;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){Col&c=*cols[j];Pol h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}if(!one(h)){for(auto&[r,a]:c)a=divexact(a,h);changed++;}}std::cout<<"CONDITIONAL_FULL_SOURCE_COLUMN_GCD_ROUND "<<gcdrounds<<" changed "<<changed<<" seconds "<<seconds()<<std::endl;if(!changed)break;continue;}
 Col&pivot=*cols[pc];Pol p=pivot.at(pr);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
 for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1)){for(auto&[r,v]:c)v=mul(v,p1);if(j>=ns)scaleop(*scales[j-ns],p1,1);}
 for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}if(c.count(pr))throw std::runtime_error("pivot row survived");normalize(c,j);}
 for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();
 if(pivots.size()%10==0){totalterms=0;maxdegree=0;for(auto&c:cols)if(c)for(auto&[r,p]:*c){totalterms+=fmpz_mpoly_length(p.p,CTX);maxdegree=std::max(maxdegree,(long)fmpz_mpoly_total_degree_si(p.p,CTX));}std::cout<<"CONDITIONAL_EXACT_MONOMIAL_PIVOTS "<<pivots.size()<<" allterms "<<totalterms<<" maxdegree "<<maxdegree<<" seconds "<<seconds()<<std::endl;if(totalterms>3000000||maxdegree>64){reason="SIZE_GUARD_INCONCLUSIVE_PREFIX_ONLY";break;}}
 }
 if(seconds()>=budget)reason="TIME_GUARD_INCONCLUSIVE_PREFIX_ONLY";uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;
 std::ofstream out(std::string(argv[2])+".bin",std::ios::binary);auto w32=[&](uint32_t v){out.write((char*)&v,4);};auto w64=[&](uint64_t v){out.write((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(nt);size_t terms=0;
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){w32(keys[j]);Col&c=*cols[j];std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[row,p]:c)order.emplace_back(vkeys[row],row);std::sort(order.begin(),order.end());w32(order.size());for(auto[rowkey,row]:order){Pol&p=c.at(row);w64(rowkey);slong n=fmpz_mpoly_length(p.p,CTX);w32(n);terms+=n;for(slong a=0;a<n;a++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,p.p,a,CTX);if(ex[0]>255||ex[1]>255||ex[2])throw std::runtime_error("exponent bound");w32(ex[0]|(ex[1]<<8));fmpz_mpoly_get_term_coeff_fmpz(tmp,p.p,a,CTX);char*ptr=fmpz_get_str(nullptr,10,tmp);std::string c(ptr);flint_free(ptr);w32(c.size());out.write(c.data(),c.size());}}}out.close();if(!out)throw std::runtime_error("write failed");
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<"0 "<<pivots.size()<<"\n";for(auto[a,b]:pivots)seq<<a<<" "<<b<<"\n";
 std::ofstream meta(std::string(argv[2])+".json");meta<<"{\"status\":\"EXACT_CONDITIONAL_GENERIC_PREFIX_ONLY_NOT_MEMBERSHIP_PROOF\",\"reason\":\""<<reason<<"\",\"pivots\":"<<pivots.size()<<",\"active_sources\":"<<active<<",\"targets\":"<<nt<<",\"output_terms\":"<<terms<<",\"target_monomial_scales\":[";for(uint32_t j=0;j<nt;j++){char*cc=fmpq_get_str(nullptr,10,scales[j]->c);meta<<(j?",":"")<<"{\"target_key\":"<<keys[ns+j]<<",\"scalar\":\""<<cc<<"\",\"k_power\":"<<scales[j]->ex[0]<<",\"tau_power\":"<<scales[j]->ex[1]<<"}";flint_free(cc);}meta<<"],\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"EXACT_CONDITIONAL_PREFIX_COMPLETE pivots "<<pivots.size()<<" active "<<active<<" reason "<<reason<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
