#include <flint/nmod_mpoly.h>
#include <algorithm>
#include <omp.h>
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
void mon_primitive(Col&c){if(c.empty())return;Poly h;nmod_mpoly_term_content(h.a,c.begin()->second.a,CTX);for(auto&e:c){if(nmod_mpoly_is_one(h.a,CTX))break;Poly m,g;nmod_mpoly_term_content(m.a,e.second.a,CTX);if(!nmod_mpoly_gcd(g.a,h.a,m.a,CTX))throw std::runtime_error("monomial gcd failed");h=std::move(g);}if(!nmod_mpoly_is_one(h.a,CTX))for(auto&e:c){Poly q;if(!nmod_mpoly_divides(q.a,e.second.a,h.a,CTX))throw std::runtime_error("monomial division failed");e.second=std::move(q);}}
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
 for(auto&c:cols)if(c)mon_primitive(*c);
 std::vector<uint64_t>versions(cols.size(),0);using Item=std::tuple<int,uint64_t,uint64_t,uint32_t,uint64_t,uint32_t>;std::priority_queue<Item,std::vector<Item>,std::greater<Item>>heap;
 auto istarget=[&](uint32_t r){for(uint32_t j=ns;j<ns+nt;j++)if(cols[j]->count(r))return true;return false;};
 auto best=[&](uint32_t j)->Item{
  int clsbest=2;uint64_t costbest=UINT64_MAX,keybest=UINT64_MAX;uint32_t rbest=UINT32_MAX;
  for(auto& entry:*cols[j]){uint32_t r=entry.first;if(nmod_mpoly_length(entry.second.a,CTX)!=1)continue;int cls=directed&&!istarget(r)?1:0;uint64_t cost=(cols[j]->size()-1)*(rows[r].size()-1)*(1+nmod_mpoly_total_degree_si(entry.second.a,CTX)),key=rowkeys[r];if(std::tie(cls,cost,key)<std::tie(clsbest,costbest,keybest)){clsbest=cls;costbest=cost;keybest=key;rbest=r;}}
  return Item(clsbest,costbest,versions[j],j,keybest,rbest);
 };
 auto enqueue=[&](uint32_t j){if(j>=ns||!cols[j])return;auto it=best(j);if(std::get<0>(it)<2)heap.push(it);};std::vector<std::tuple<uint32_t,uint64_t,uint32_t>> replay;std::unordered_map<uint32_t,uint32_t> sourceindex;for(uint32_t j=0;j<ns;j++)sourceindex[sourcekeys[j]]=j;
 if(argc>5){std::ifstream q(argv[5]);uint32_t pp,n;q>>pp>>n;if(pp!=p)throw std::runtime_error("replay prime mismatch");for(uint32_t k=0;k<n;k++){uint32_t c,a;uint64_t r;q>>c>>r>>a;replay.emplace_back(c,r,a);}}
 size_t replaypos=0;bool heapready=replay.empty();if(heapready)for(uint32_t j=0;j<ns;j++)enqueue(j);

 std::vector<std::tuple<uint32_t,uint64_t,uint32_t>>pivots;uint64_t updates=0,products=0;std::string reason="NO_CONSTANT_PIVOTS";auto eliminationstart=seconds();
 while(true){
  if(!heapready&&replaypos==replay.size()){heapready=true;for(uint32_t j=0;j<ns;j++)enqueue(j);std::cout<<"CPP_REPLAY_COMPLETE "<<replaypos<<" seconds "<<seconds()<<std::endl;}
  if(heapready&&heap.empty())break;
  if(seconds()-eliminationstart>budget){reason="TIME_BUDGET";break;}
  uint32_t j,r;bool replaying=replaypos<replay.size();
  if(replaying){auto[ck,rk,expected]=replay[replaypos++];j=sourceindex.at(ck);r=rowids.at(rk);if(!cols[j]||!nmod_mpoly_is_ui(cols[j]->at(r).a,CTX)||nmod_mpoly_get_ui(cols[j]->at(r).a,CTX)!=expected)throw std::runtime_error("replay constant pivot mismatch");}
  else{auto item=heap.top();heap.pop();auto[cls,cost,ver,jj,key,rr]=item;j=jj;r=rr;if(!cols[j]||versions[j]!=ver)continue;auto fresh=best(j);if(std::get<0>(fresh)>=2)continue;if(fresh!=item){heap.push(fresh);continue;}}
  auto pivot=std::move(cols[j]);uint32_t co=nmod_mpoly_get_term_coeff_ui(pivot->at(r).a,0,CTX);uint64_t inv=power(co,p-2,p);if(co!=1)for(auto&entry:*pivot)nmod_mpoly_scalar_mul_ui(entry.second.a,entry.second.a,inv,CTX);
  Poly pivotmon(pivot->at(r));
  std::vector<uint32_t>others;others.reserve(rows[r].size());for(auto k:rows[r])if(k!=j)others.push_back(k);for(auto&entry:*pivot)rows[entry.first].erase(j);versions[j]++;
  std::vector<std::vector<uint32_t>> added(others.size()),removed(others.size());uint64_t newproducts=0;
  #pragma omp parallel for schedule(dynamic,1) num_threads(2) reduction(+:newproducts) if(others.size()>8)
  for(size_t oi=0;oi<others.size();oi++){auto k=others[oi];if(!cols[k])continue;Col&col=*cols[k];Poly factor(col.at(r));if(!nmod_mpoly_is_one(pivotmon.a,CTX))for(auto&e:col)nmod_mpoly_mul(e.second.a,e.second.a,pivotmon.a,CTX);for(auto&entry:*pivot){uint32_t rr=entry.first;Poly product;nmod_mpoly_mul(product.a,factor.a,entry.second.a,CTX);newproducts++;auto it=col.find(rr);if(it==col.end()){nmod_mpoly_neg(product.a,product.a,CTX);if(!nmod_mpoly_is_zero(product.a,CTX)){col.emplace(rr,std::move(product));added[oi].push_back(rr);}}else{nmod_mpoly_sub(it->second.a,it->second.a,product.a,CTX);if(nmod_mpoly_is_zero(it->second.a,CTX)){col.erase(it);removed[oi].push_back(rr);}}}mon_primitive(col);versions[k]++;}
  products+=newproducts;updates+=others.size();for(size_t oi=0;oi<others.size();oi++){auto k=others[oi];for(auto rr:added[oi])rows[rr].insert(k);for(auto rr:removed[oi])rows[rr].erase(k);}if(heapready)for(auto k:others)enqueue(k);
  pivots.emplace_back(sourcekeys[j],rowkeys[r],co);
  bool zero=true;for(uint32_t k=ns;k<ns+nt;k++)if(!cols[k]->empty())zero=false;if(zero){reason="ALL_TARGETS_ZERO";break;}
  if(pivots.size()%50==0){uint64_t allterms=0;slong allmaxdegree=0;for(auto&c:cols)if(c)for(auto&e:*c){allterms+=nmod_mpoly_length(e.second.a,CTX);allmaxdegree=std::max(allmaxdegree,nmod_mpoly_total_degree_si(e.second.a,CTX));}if(allterms>20000000||allmaxdegree>120){reason="GLOBAL_TERM_DEGREE_LIMIT_INCONCLUSIVE";break;}slong maxdegree=0;std::cout<<"CPP_LAURENT_UNIT_PIVOTS "<<pivots.size()<<" target_rows";for(uint32_t k=ns;k<ns+nt;k++){std::cout<<" "<<cols[k]->size();for(auto&entry:*cols[k])maxdegree=std::max(maxdegree,nmod_mpoly_total_degree_si(entry.second.a,CTX));}std::cout<<" degree "<<maxdegree<<" updates "<<updates<<" products "<<products<<" seconds "<<seconds()<<std::endl;if(maxdegree>100){reason="DEGREE_LIMIT";break;}}
 }
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<p<<" "<<pivots.size()<<"\n";for(auto[c,r,co]:pivots)seq<<c<<" "<<r<<" "<<co<<"\n";
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"GF_GLOBAL_POLYNOMIAL_NATIVE_UNIT_DISCOVERY_NOT_QQ_PROOF\",\"reason\":\""<<reason<<"\",\"pivots\":"<<pivots.size()<<",\"target_rows\":[";for(uint32_t k=ns;k<ns+nt;k++){if(k>ns)report<<",";report<<cols[k]->size();}report<<"],\"updates\":"<<updates<<",\"polynomial_products\":"<<products<<",\"seconds\":"<<seconds()<<"}\n";
 std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t a){state.write((char*)&a,4);};auto w64=[&](uint64_t a){state.write((char*)&a,8);};uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;w32(0x4153344D);w32(p);w32(active);w32(nt);
 for(uint32_t j=0;j<ns+nt;j++){if(!cols[j])continue;w32(sourcekeys[j]);w32(cols[j]->size());for(auto&entry:*cols[j]){w64(rowkeys[entry.first]);slong length=nmod_mpoly_length(entry.second.a,CTX);w32(length);for(slong k=0;k<length;k++){ulong e[3];nmod_mpoly_get_term_exp_ui(e,entry.second.a,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("checkpoint exponent exceeds byte format");w32(e[0]|(e[1]<<8)|(e[2]<<16));w32(nmod_mpoly_get_term_coeff_ui(entry.second.a,k,CTX));}}}state.close();
 std::cout<<"CPP_LAURENT_UNIT_FINAL "<<reason<<" pivots "<<pivots.size()<<" target_rows";for(uint32_t k=ns;k<ns+nt;k++)std::cout<<" "<<cols[k]->size();std::cout<<" seconds "<<seconds()<<std::endl;
 return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
}
