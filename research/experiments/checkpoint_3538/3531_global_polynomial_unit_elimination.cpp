#include <flint/nmod_mpoly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <queue>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static nmod_mpoly_ctx_t CTX;
struct Poly {
 nmod_mpoly_t a;
 Poly(){nmod_mpoly_init(a,CTX);}~Poly(){nmod_mpoly_clear(a,CTX);}
 Poly(const Poly&o){nmod_mpoly_init(a,CTX);nmod_mpoly_set(a,o.a,CTX);}
 Poly(Poly&&o)noexcept{nmod_mpoly_init(a,CTX);nmod_mpoly_swap(a,o.a,CTX);}
 Poly&operator=(const Poly&o){if(this!=&o)nmod_mpoly_set(a,o.a,CTX);return*this;}
 Poly&operator=(Poly&&o)noexcept{if(this!=&o)nmod_mpoly_swap(a,o.a,CTX);return*this;}
};
using Col=std::unordered_map<uint32_t,Poly>;
uint32_t read32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short binary input");return v;}
uint64_t read64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short binary input");return v;}
uint64_t power(uint64_t a,uint64_t b,uint64_t p){uint64_t r=1;for(;b;b>>=1,a=a*a%p)if(b&1)r=r*a%p;return r;}
int main(int argc,char**argv){
 if(argc<4){std::cerr<<"matrix.bin output_prefix seconds [target_directed]\n";return 2;}
 try{
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream f(argv[1],std::ios::binary);if(read32(f)!=0x4153344D)throw std::runtime_error("bad matrix magic");uint32_t p=read32(f),ns=read32(f),nt=read32(f);double budget=std::stod(argv[3]);bool directed=argc>4&&std::stoi(argv[4]);nmod_mpoly_ctx_init(CTX,3,ORD_LEX,p);
 std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>sourcekeys;std::unordered_map<uint64_t,uint32_t>rowids;std::vector<uint64_t>rowkeys;std::vector<std::unordered_set<uint32_t>>rows;uint64_t initialentries=0,initialterms=0;
 for(uint32_t j=0;j<ns+nt;j++){
  sourcekeys.push_back(read32(f));uint32_t count=read32(f);auto col=std::make_unique<Col>();col->reserve(count*2);
  for(uint32_t k=0;k<count;k++){
   uint64_t key=read64(f);auto found=rowids.find(key);uint32_t r;
   if(found==rowids.end()){r=rowkeys.size();rowkeys.push_back(key);rows.emplace_back();rowids.emplace(key,r);}else r=found->second;
   uint32_t n=read32(f);Poly q;for(uint32_t z=0;z<n;z++){uint32_t mon=read32(f),co=read32(f);ulong exp[3]={mon&255,(mon>>8)&255,(mon>>16)&255};nmod_mpoly_set_coeff_ui_ui(q.a,co,exp,CTX);}if(nmod_mpoly_is_zero(q.a,CTX))throw std::runtime_error("zero stored coefficient");col->emplace(r,std::move(q));rows[r].insert(j);initialentries++;initialterms+=n;
  }cols.push_back(std::move(col));
 }
 std::cout<<"CPP_M5_LOADED sources "<<ns<<" rows "<<rows.size()<<" entries "<<initialentries<<" terms "<<initialterms<<" seconds "<<seconds()<<std::endl;
 std::vector<uint64_t>versions(cols.size(),0);using Item=std::tuple<int,uint64_t,uint64_t,uint32_t,uint64_t,uint32_t>;std::priority_queue<Item,std::vector<Item>,std::greater<Item>>heap;
 auto istarget=[&](uint32_t r){for(uint32_t j=ns;j<ns+nt;j++)if(cols[j]->count(r))return true;return false;};
 auto best=[&](uint32_t j)->Item{
  int clsbest=2;uint64_t costbest=UINT64_MAX,keybest=UINT64_MAX;uint32_t rbest=UINT32_MAX;
  for(auto& entry:*cols[j]){uint32_t r=entry.first;if(!nmod_mpoly_is_ui(entry.second.a,CTX))continue;int cls=directed&&!istarget(r)?1:0;uint64_t cost=(cols[j]->size()-1)*(rows[r].size()-1),key=rowkeys[r];if(std::tie(cls,cost,key)<std::tie(clsbest,costbest,keybest)){clsbest=cls;costbest=cost;keybest=key;rbest=r;}}
  return Item(clsbest,costbest,versions[j],j,keybest,rbest);
 };
 auto enqueue=[&](uint32_t j){if(j>=ns||!cols[j])return;auto it=best(j);if(std::get<0>(it)<2)heap.push(it);};for(uint32_t j=0;j<ns;j++)enqueue(j);
 std::vector<std::tuple<uint32_t,uint64_t,uint32_t>>pivots;uint64_t updates=0,products=0;std::string reason="NO_CONSTANT_PIVOTS";auto eliminationstart=seconds();
 while(!heap.empty()){
  if(seconds()-eliminationstart>budget){reason="TIME_BUDGET";break;}
  auto item=heap.top();heap.pop();auto[cls,cost,ver,j,key,r]=item;if(!cols[j]||versions[j]!=ver)continue;auto fresh=best(j);if(std::get<0>(fresh)>=2)continue;if(fresh!=item){heap.push(fresh);continue;}
  auto pivot=std::move(cols[j]);uint32_t co=nmod_mpoly_get_ui(pivot->at(r).a,CTX);uint64_t inv=power(co,p-2,p);if(co!=1)for(auto&entry:*pivot)nmod_mpoly_scalar_mul_ui(entry.second.a,entry.second.a,inv,CTX);
  std::vector<uint32_t>others;others.reserve(rows[r].size());for(auto k:rows[r])if(k!=j)others.push_back(k);for(auto&entry:*pivot)rows[entry.first].erase(j);versions[j]++;
  for(auto k:others){if(!cols[k])continue;Col&col=*cols[k];Poly factor(col.at(r));for(auto&entry:*pivot){uint32_t rr=entry.first;Poly product;nmod_mpoly_mul(product.a,factor.a,entry.second.a,CTX);products++;auto it=col.find(rr);if(it==col.end()){nmod_mpoly_neg(product.a,product.a,CTX);if(!nmod_mpoly_is_zero(product.a,CTX)){col.emplace(rr,std::move(product));rows[rr].insert(k);}}else{nmod_mpoly_sub(it->second.a,it->second.a,product.a,CTX);if(nmod_mpoly_is_zero(it->second.a,CTX)){col.erase(it);rows[rr].erase(k);}}}versions[k]++;updates++;enqueue(k);}
  pivots.emplace_back(sourcekeys[j],rowkeys[r],co);
  bool zero=true;for(uint32_t k=ns;k<ns+nt;k++)if(!cols[k]->empty())zero=false;if(zero){reason="ALL_TARGETS_ZERO";break;}
  if(pivots.size()%50==0){slong maxdegree=0;std::cout<<"CPP_UNIT_PIVOTS "<<pivots.size()<<" target_rows";for(uint32_t k=ns;k<ns+nt;k++){std::cout<<" "<<cols[k]->size();for(auto&entry:*cols[k])maxdegree=std::max(maxdegree,nmod_mpoly_total_degree_si(entry.second.a,CTX));}std::cout<<" degree "<<maxdegree<<" updates "<<updates<<" products "<<products<<" seconds "<<seconds()<<std::endl;if(maxdegree>100){reason="DEGREE_LIMIT";break;}}
 }
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<p<<" "<<pivots.size()<<"\n";for(auto[c,r,co]:pivots)seq<<c<<" "<<r<<" "<<co<<"\n";
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"GF_GLOBAL_POLYNOMIAL_NATIVE_UNIT_DISCOVERY_NOT_QQ_PROOF\",\"reason\":\""<<reason<<"\",\"pivots\":"<<pivots.size()<<",\"target_rows\":[";for(uint32_t k=ns;k<ns+nt;k++){if(k>ns)report<<",";report<<cols[k]->size();}report<<"],\"updates\":"<<updates<<",\"polynomial_products\":"<<products<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"CPP_UNIT_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t k=ns;k<ns+nt;k++)std::cout<<" "<<cols[k]->size();std::cout<<" seconds "<<seconds()<<std::endl;
 return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
}
