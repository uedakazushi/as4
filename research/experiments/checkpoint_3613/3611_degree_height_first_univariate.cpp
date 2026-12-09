#include <flint/fmpz_poly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <stdexcept>
#include <omp.h>
struct Z{fmpz_poly_t p;Z(){fmpz_poly_init(p);}Z(const Z&b){fmpz_poly_init(p);fmpz_poly_set(p,b.p);}Z(Z&&b)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,b.p);}~Z(){fmpz_poly_clear(p);}Z&operator=(const Z&b){if(this!=&b)fmpz_poly_set(p,b.p);return*this;}Z&operator=(Z&&b)noexcept{fmpz_poly_swap(p,b.p);return*this;}};
using Col=std::unordered_map<uint32_t,Z>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}int64_t ri64(std::istream&f){int64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool one(const Z&a){return fmpz_poly_is_one(a.p);}bool nz(const Z&a){return!fmpz_poly_is_zero(a.p);}Z mul(const Z&a,const Z&b){Z c;fmpz_poly_mul(c.p,a.p,b.p);return c;}Z gcd(const Z&a,const Z&b){Z c;fmpz_poly_gcd(c.p,a.p,b.p);return c;}Z divexact(const Z&a,const Z&b){Z q,r;fmpz_poly_divrem(q.p,r.p,a.p,b.p);if(nz(r))throw std::runtime_error("nonexact integer polynomial division");return q;}
int main(int argc,char**argv){try{if(argc<4)return 2;auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153345A&&magic!=0x41533453)throw std::runtime_error("bad magic");r32(f);uint32_t ns=r32(f),nt=r32(f);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<uint64_t>vkeys;std::vector<std::unordered_set<uint32_t>>rows;
for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t nn=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<nn;k++){auto vk=r64(f);uint32_t id;auto it=ids.find(vk);if(it==ids.end()){id=vkeys.size();ids[vk]=id;vkeys.push_back(vk);rows.emplace_back();}else id=it->second;Z p;uint32_t n=r32(f);if(magic==0x4153345A){for(uint32_t e=0;e<n;e++)fmpz_poly_set_coeff_si(p.p,e,ri64(f));}else{std::string str(n,0);f.read(str.data(),n);if(!f||fmpz_poly_set_str(p.p,str.c_str()))throw std::runtime_error("invalid checkpoint polynomial");}if(nz(p)){c->emplace(id,std::move(p));rows[id].insert(j);}}cols.push_back(std::move(c));}
std::vector<std::pair<uint32_t,uint64_t>>replay;std::unordered_map<uint32_t,uint32_t>keyindex;for(uint32_t j=0;j<keys.size();j++)keyindex[keys[j]]=j;if(argc>4){std::ifstream sf(argv[4]);uint32_t key;uint64_t vk;while(sf>>key>>vk)replay.emplace_back(key,vk);if(replay.empty())throw std::runtime_error("empty pivot replay");}size_t replaypos=0;
uint64_t divisions=0,updates=0;size_t pivots=0;std::vector<uint32_t>pivcols,pivrows;std::vector<std::string>nonconstantfactors;
auto factor=[&](const Z&p){if(fmpz_poly_degree(p.p)>0&&nonconstantfactors.size()<100000){char*s=fmpz_poly_get_str(p.p);nonconstantfactors.emplace_back(s);flint_free(s);}};
auto primitive=[&](Col&c){if(c.empty())return;Z h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcd(h,a);}if(!one(h)){factor(h);for(auto&[r,a]:c)a=divexact(a,h);divisions++;}};
for(auto&c:cols)primitive(*c);
std::cout<<"PARALLEL_EXACT_ZZ_ELL_LOADED sources "<<ns<<" targets "<<nt<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;
auto targetcounts=[&](){std::vector<size_t>v;for(size_t j=ns;j<cols.size();j++)v.push_back(cols[j]->size());return v;};bool partial=false;
while(seconds()<budget){bool found=false;uint32_t pc=0,pr=0;std::tuple<long,long,uint64_t,size_t,uint32_t,uint32_t>best;
 if(argc>4){if(replaypos>=replay.size())break;auto [key,vk]=replay[replaypos++];if(!keyindex.count(key)||!ids.count(vk))throw std::runtime_error("missing replay source/monomial");pc=keyindex.at(key);pr=ids.at(vk);if(pc>=ns||!cols[pc]||!cols[pc]->count(pr))throw std::runtime_error("invalid prescribed pivot");found=true;}else{
 for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){size_t n=cols[j]->size();for(auto&[r,a]:*cols[j]){long d=fmpz_poly_degree(a.p);uint64_t cost=uint64_t(n-1)*(rows[r].size()-1)*(1+uint64_t(d));auto score=std::make_tuple(d,std::abs(fmpz_poly_max_bits(a.p)),cost,n,j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}}
 }
 if(!found)break;Col&pivot=*cols[pc];Z p=pivot.at(pr);factor(p);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());partial=false;
 struct Delta{std::vector<uint32_t>add,remove;bool divided=false;std::string factor,error;};std::vector<Delta>deltas(affected.size());
 #pragma omp parallel for schedule(dynamic,1) num_threads(4)
 for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];try{Col&c=*cols[j];Z a=c.at(pr),h=gcd(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
  for(auto&[r,v]:pivot){Z bb=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_poly_neg(bb.p,bb.p);if(nz(bb)){c.emplace(r,std::move(bb));dd.add.push_back(r);}}else{fmpz_poly_sub(it->second.p,it->second.p,bb.p);if(!nz(it->second)){c.erase(it);dd.remove.push_back(r);}}}
  if(c.count(pr))throw std::runtime_error("pivot row survived");if(!c.empty()){Z hh=c.begin()->second;for(auto&[r,v]:c){if(one(hh))break;hh=gcd(hh,v);}if(!one(hh)){if(fmpz_poly_degree(hh.p)>0){char*str=fmpz_poly_get_str(hh.p);dd.factor=str;flint_free(str);}for(auto&[r,v]:c)v=divexact(v,hh);dd.divided=true;}}
 }catch(const std::exception&e){dd.error=e.what();}}
 for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];if(!dd.error.empty())throw std::runtime_error(dd.error);for(auto r:dd.add)rows[r].insert(j);for(auto r:dd.remove)rows[r].erase(j);if(dd.divided)divisions++;if(!dd.factor.empty()&&nonconstantfactors.size()<100000)nonconstantfactors.push_back(std::move(dd.factor));updates++;}
 if(partial)break;for(auto&[r,a]:pivot)rows[r].erase(pc);cols[pc].reset();pivcols.push_back(pc);pivrows.push_back(pr);pivots++;
 if(pivots%10==0){size_t nn=0,active=0;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){active++;nn+=cols[j]->size();}auto ts=targetcounts();std::cout<<"ZZ_FRACTIONFREE_PIVOT "<<pivots<<" active "<<active<<" sourceentries "<<nn<<" pivotdeg "<<fmpz_poly_degree(p.p)<<" targetrows";for(auto v:ts)std::cout<<" "<<v;std::cout<<" seconds "<<seconds()<<std::endl;}
 bool all=true;for(size_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all)break;
}
auto counts=targetcounts();size_t zero=std::count(counts.begin(),counts.end(),0);std::ofstream report(std::string(argv[2])+".json");report<<"{\"status\":\""<<(zero==nt?"EXACT_GENERIC_QQ_ELL_TARGET_MEMBERSHIP_ALL_ZERO":"PARTIAL_EXACT_POLYNOMIAL_ELIMINATION_NOT_NECESSITY")<<"\",\"pivots\":"<<pivots<<",\"target_zero_count\":"<<zero<<",\"target_rows\":[";for(size_t i=0;i<counts.size();i++)report<<(i?",":"")<<counts[i];report<<"],\"column_updates\":"<<updates<<",\"primitive_divisions\":"<<divisions<<",\"partial_pivot\":"<<(partial?"true":"false")<<",\"seconds\":"<<seconds()<<"}\n";
std::ofstream factors(std::string(argv[2])+"_generic_factors.txt");for(auto&s:nonconstantfactors)factors<<s<<"\n";std::ofstream seq(std::string(argv[2])+"_pivots.txt");for(size_t i=0;i<pivcols.size();i++)seq<<keys[pivcols[i]]<<" "<<vkeys[pivrows[i]]<<"\n";long maxdeg=0,maxbits=0;size_t finalentries=0;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t x){state.write((char*)&x,4);};auto w64=[&](uint64_t x){state.write((char*)&x,8);};w32(0x41533453);w32(0);w32(ns);w32(nt);for(size_t j=0;j<cols.size();j++){w32(keys[j]);w32(cols[j]?cols[j]->size():0);if(cols[j])for(auto&[r,a]:*cols[j]){maxdeg=std::max(maxdeg,fmpz_poly_degree(a.p));maxbits=std::max(maxbits,std::abs(fmpz_poly_max_bits(a.p)));finalentries++;w64(vkeys[r]);char*ss=fmpz_poly_get_str(a.p);std::string str(ss);flint_free(ss);w32(str.size());state.write(str.data(),str.size());}}state.close();if(!state)throw std::runtime_error("checkpoint write failed");std::ofstream stats(std::string(argv[2])+"_stats.json");stats<<"{\"max_parameter_degree\":"<<maxdeg<<",\"max_integer_coefficient_bits\":"<<maxbits<<",\"remaining_entries\":"<<finalentries<<",\"recorded_nonconstant_factors\":"<<nonconstantfactors.size()<<",\"prescribed_replay\":"<<(argc>4?"true":"false")<<"}\n";
std::cout<<"PARALLEL_EXACT_ZZ_ELL_FINAL pivots "<<pivots<<" zero_targets "<<zero<<" partial_pivot "<<partial<<" seconds "<<seconds()<<std::endl;return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
