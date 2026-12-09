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
struct Z{fmpz_poly_t p;Z(){fmpz_poly_init(p);}Z(const Z&b){fmpz_poly_init(p);fmpz_poly_set(p,b.p);}Z(Z&&b)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,b.p);}~Z(){fmpz_poly_clear(p);}Z&operator=(const Z&b){if(this!=&b)fmpz_poly_set(p,b.p);return*this;}Z&operator=(Z&&b)noexcept{fmpz_poly_swap(p,b.p);return*this;}};
using Col=std::unordered_map<uint32_t,Z>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}int64_t ri64(std::istream&f){int64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool one(const Z&a){return fmpz_poly_is_one(a.p);}bool nz(const Z&a){return!fmpz_poly_is_zero(a.p);}Z mul(const Z&a,const Z&b){Z c;fmpz_poly_mul(c.p,a.p,b.p);return c;}Z gcd(const Z&a,const Z&b){Z c;fmpz_poly_gcd(c.p,a.p,b.p);return c;}Z divexact(const Z&a,const Z&b){Z q,r;fmpz_poly_divrem(q.p,r.p,a.p,b.p);if(nz(r))throw std::runtime_error("nonexact integer polynomial division");return q;}
int main(int argc,char**argv){try{if(argc<4)return 2;auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153345A)throw std::runtime_error("bad magic");r32(f);uint32_t ns=r32(f),nt=r32(f);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<uint64_t>vkeys;std::vector<std::unordered_set<uint32_t>>rows;
for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t nn=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<nn;k++){auto vk=r64(f);uint32_t id;auto it=ids.find(vk);if(it==ids.end()){id=vkeys.size();ids[vk]=id;vkeys.push_back(vk);rows.emplace_back();}else id=it->second;Z p;uint32_t n=r32(f);for(uint32_t e=0;e<n;e++)fmpz_poly_set_coeff_si(p.p,e,ri64(f));if(nz(p)){c->emplace(id,std::move(p));rows[id].insert(j);}}cols.push_back(std::move(c));}
uint64_t divisions=0,updates=0;size_t pivots=0;std::vector<uint32_t>pivcols,pivrows;std::vector<std::string>nonconstantfactors;
auto factor=[&](const Z&p){if(fmpz_poly_degree(p.p)>0&&nonconstantfactors.size()<100000){char*s=fmpz_poly_get_str(p.p);nonconstantfactors.emplace_back(s);flint_free(s);}};
auto primitive=[&](Col&c){if(c.empty())return;Z h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcd(h,a);}if(!one(h)){factor(h);for(auto&[r,a]:c)a=divexact(a,h);divisions++;}};
for(auto&c:cols)primitive(*c);
std::cout<<"EXACT_ZZ_ELL_LOADED sources "<<ns<<" targets "<<nt<<" rows "<<rows.size()<<" seconds "<<seconds()<<std::endl;
auto targetcounts=[&](){std::vector<size_t>v;for(size_t j=ns;j<cols.size();j++)v.push_back(cols[j]->size());return v;};bool partial=false;
while(seconds()<budget){bool found=false;uint32_t pc=0,pr=0;std::tuple<uint64_t,long,size_t,uint32_t,uint32_t>best;
 for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){size_t n=cols[j]->size();for(auto&[r,a]:*cols[j]){long d=fmpz_poly_degree(a.p);uint64_t cost=uint64_t(n-1)*(rows[r].size()-1)*(1+uint64_t(d));auto score=std::make_tuple(cost,d,n,j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}}
 if(!found)break;Col&pivot=*cols[pc];Z p=pivot.at(pr);factor(p);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());partial=false;
 for(auto j:affected){if(j==pc)continue;Col&c=*cols[j];Z a=c.at(pr),h=gcd(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
  for(auto&[r,v]:pivot){Z b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_poly_neg(b.p,b.p);if(nz(b)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_poly_sub(it->second.p,it->second.p,b.p);if(!nz(it->second)){c.erase(it);rows[r].erase(j);}}}
  if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);updates++;if(seconds()>=budget){partial=true;break;}
 }
 if(partial)break;for(auto&[r,a]:pivot)rows[r].erase(pc);cols[pc].reset();pivcols.push_back(pc);pivrows.push_back(pr);pivots++;
 if(pivots%25==0){size_t nn=0,active=0;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){active++;nn+=cols[j]->size();}auto ts=targetcounts();std::cout<<"ZZ_FRACTIONFREE_PIVOT "<<pivots<<" active "<<active<<" sourceentries "<<nn<<" pivotdeg "<<fmpz_poly_degree(p.p)<<" targetrows";for(auto v:ts)std::cout<<" "<<v;std::cout<<" seconds "<<seconds()<<std::endl;}
 bool all=true;for(size_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all)break;
}
auto counts=targetcounts();size_t zero=std::count(counts.begin(),counts.end(),0);std::ofstream report(std::string(argv[2])+".json");report<<"{\"status\":\""<<(zero==nt?"EXACT_GENERIC_QQ_ELL_TARGET_MEMBERSHIP_ALL_ZERO":"PARTIAL_EXACT_POLYNOMIAL_ELIMINATION_NOT_NECESSITY")<<"\",\"pivots\":"<<pivots<<",\"target_zero_count\":"<<zero<<",\"target_rows\":[";for(size_t i=0;i<counts.size();i++)report<<(i?",":"")<<counts[i];report<<"],\"column_updates\":"<<updates<<",\"primitive_divisions\":"<<divisions<<",\"partial_pivot\":"<<(partial?"true":"false")<<",\"seconds\":"<<seconds()<<"}\n";
std::ofstream factors(std::string(argv[2])+"_generic_factors.txt");for(auto&s:nonconstantfactors)factors<<s<<"\n";std::ofstream seq(std::string(argv[2])+"_pivots.txt");for(size_t i=0;i<pivcols.size();i++)seq<<keys[pivcols[i]]<<" "<<vkeys[pivrows[i]]<<"\n";std::cout<<"EXACT_ZZ_ELL_FINAL pivots "<<pivots<<" zero_targets "<<zero<<" partial_pivot "<<partial<<" seconds "<<seconds()<<std::endl;return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
