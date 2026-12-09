#include <omp.h>
#include <flint/nmod_mpoly.h>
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
static nmod_mpoly_ctx_t CTX;
struct Pol { nmod_mpoly_t p; Pol(){nmod_mpoly_init(p,CTX);} Pol(const Pol&a){nmod_mpoly_init(p,CTX);nmod_mpoly_set(p,a.p,CTX);} Pol(Pol&&a)noexcept{nmod_mpoly_init(p,CTX);nmod_mpoly_swap(p,a.p,CTX);} ~Pol(){nmod_mpoly_clear(p,CTX);} Pol& operator=(const Pol&a){nmod_mpoly_set(p,a.p,CTX);return *this;} Pol&operator=(Pol&&a)noexcept{nmod_mpoly_swap(p,a.p,CTX);return *this;} };
using Col=std::unordered_map<uint32_t,Pol>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool nz(const Pol&a){return !nmod_mpoly_is_zero(a.p,CTX);} bool one(const Pol&a){return nmod_mpoly_is_ui(a.p,CTX)&&nmod_mpoly_get_ui(a.p,CTX)==1;}
Pol mul(const Pol&a,const Pol&b){Pol c;nmod_mpoly_mul(c.p,a.p,b.p,CTX);return c;}
Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!nmod_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failed");return c;}
Pol divexact(const Pol&a,const Pol&b){Pol c;if(!nmod_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact division");return c;}
void primitive(Col&c){if(c.empty())return;std::vector<const Pol*>co;co.reserve(c.size());for(auto&[r,a]:c)co.push_back(&a);std::sort(co.begin(),co.end(),[](auto a,auto b){auto na=nmod_mpoly_length(a->p,CTX),nb=nmod_mpoly_length(b->p,CTX);if(na!=nb)return na<nb;return nmod_mpoly_total_degree_si(a->p,CTX)<nmod_mpoly_total_degree_si(b->p,CTX);});Pol h=*co.front();for(auto a:co){if(one(h))break;h=gcdp(h,*a);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}
int main(int argc,char**argv){try{
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344D)throw std::runtime_error("bad magic");uint32_t prime=r32(f),ns=r32(f),nt=r32(f);nmod_mpoly_ctx_init(CTX,3,ORD_LEX,prime);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f),co=r32(f);ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};nmod_mpoly_set_coeff_ui_ui(a.p,co,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}
 std::ofstream rel(std::string(argv[2])+"_relations.bin",std::ios::binary);auto rw32=[&](uint32_t v){rel.write((char*)&v,4);};auto rw64=[&](uint64_t v){rel.write((char*)&v,8);};rw32(0x4D344D50);
 for(auto&c:cols)primitive(*c);std::cout<<"GF_FRACTIONFREE_LOADED "<<ns<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="NO_SOURCE_PIVOTS";
 while(seconds()<budget){bool found=false;uint32_t pc=0,pr=0;std::tuple<int,uint64_t,long,slong,uint32_t,uint32_t>best;
  for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,a]:*cols[j]){long d=nmod_mpoly_total_degree_si(a.p,CTX);slong terms=nmod_mpoly_length(a.p,CTX);uint64_t cost=uint64_t(cols[j]->size()-1)*(rows[r].size()-1)*(1+uint64_t(d))*(1+uint64_t(terms));auto score=std::make_tuple(((vkeys[r]>>44)&15)?1:0,cost,d,terms,j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  if(!found)break;Col&pivot=*cols[pc];rw64(vkeys[pr]);rw32(pivot.size());for(auto&[r,a]:pivot){rw64(vkeys[r]);slong n=nmod_mpoly_length(a.p,CTX);rw32(n);for(slong k=0;k<n;k++){ulong e[3];nmod_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("relation exponent overflow");rw32(e[0]|(e[1]<<8)|(e[2]<<16));rw32(nmod_mpoly_get_term_coeff_ui(a.p,k,CTX));}}Pol p=pivot.at(pr);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  struct Delta{std::vector<uint32_t>add,remove;std::string error;};std::vector<Delta>deltas(affected.size());
  #pragma omp parallel for schedule(dynamic,1) num_threads(3)
  for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];try{Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){nmod_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));dd.add.push_back(r);}}else{nmod_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);dd.remove.push_back(r);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);
  }catch(const std::exception&e){dd.error=e.what();}}
  for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];auto&dd=deltas[ai];if(!dd.error.empty())throw std::runtime_error(dd.error);for(auto r:dd.add)rows[r].insert(j);for(auto r:dd.remove)rows[r].erase(j);}
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();bool all=true;for(uint32_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all){reason="ALL_TARGETS_ZERO_GF_ONLY";break;}
  if(pivots.size()%25==0){long degree=0;size_t terms=0;std::cout<<"GF_FRACTIONFREE_PIVOTS "<<pivots.size()<<" targets";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){degree=std::max(degree,(long)nmod_mpoly_total_degree_si(a.p,CTX));terms+=nmod_mpoly_length(a.p,CTX);}}std::cout<<" degree "<<degree<<" terms "<<terms<<" seconds "<<seconds()<<std::endl;if(degree>100||terms>2000000){reason="SIZE_LIMIT_INCONCLUSIVE";break;}}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 rel.close();size_t remaining=0,entries=0;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){remaining++;entries+=cols[j]->size();}std::ofstream profile(std::string(argv[2])+"_rank_profile.json");profile<<"{\"source_pivots\":"<<pivots.size()<<",\"remaining_nonzero_sources\":"<<remaining<<",\"remaining_entries\":"<<entries<<",\"seconds\":"<<seconds()<<"}\n";
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<prime<<" "<<pivots.size()<<"\n";for(auto[c,r]:pivots)seq<<c<<" "<<r<<"\n";
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};w32(0x4153344D);w32(prime);w32(active);w32(nt);
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=nmod_mpoly_length(a.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];nmod_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("exponent overflow");w32(e[0]|(e[1]<<8)|(e[2]<<16));w32(nmod_mpoly_get_term_coeff_ui(a.p,k,CTX));}}}
 std::cout<<"GF_FRACTIONFREE_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++)std::cout<<" "<<cols[j]->size();std::cout<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
