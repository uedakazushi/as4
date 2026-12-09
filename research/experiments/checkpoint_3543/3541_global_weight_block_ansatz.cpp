#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <queue>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using Col=std::unordered_map<uint32_t,uint32_t>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
uint64_t power(uint64_t a,uint64_t b,uint64_t p){uint64_t c=1;for(;b;b>>=1,a=a*a%p)if(b&1)c=c*a%p;return c;}
int main(int argc,char**argv){try{if(argc<4)return 2;auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344D)throw std::runtime_error("bad magic");uint32_t p=r32(f),ns0=r32(f),nt0=r32(f);int degree=argc>4?std::stoi(argv[4]):1;if(degree<0||degree>1)throw std::runtime_error("source degree must be0or1");int weight=argc>6?std::stoi(argv[6]):0;std::vector<uint32_t> shifts=degree?std::vector<uint32_t>{0,1,256,65536}:std::vector<uint32_t>{0};int targetdegree=argc>5?std::stoi(argv[5]):2;auto monweight=[](uint32_t m){return(2*(m&255)+4*((m>>8)&255)+3*((m>>16)&255))%6;};std::vector<uint32_t> tshifts;for(int d=0;d<=targetdegree;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++){uint32_t m=a|(b<<8)|((d-a-b)<<16);if(monweight(m)==0)tshifts.push_back(m);}uint32_t ns=0,nt=0;double budget=std::stod(argv[3]);
 std::unordered_map<uint64_t,uint32_t> vids,rids;std::vector<uint64_t> vkeys,rowkeys;std::vector<int>vweights;std::vector<std::unique_ptr<Col>>cols;std::vector<std::unordered_set<uint32_t>>rows;std::vector<uint32_t> sourcekeys;uint64_t entries=0;int selectedGroup=-1;int vc[12]={0,5,2,1,3,4,1,0,5,2,4,3};
 for(uint32_t j=0;j<ns0+nt0;j++){if(j==ns0)ns=cols.size();uint32_t source=r32(f),n=r32(f);std::vector<std::tuple<uint32_t,uint32_t,uint32_t>>terms;int baseweight=-1;
  for(uint32_t k=0;k<n;k++){uint64_t vk=r64(f);auto vi=vids.find(vk);uint32_t vid;if(vi==vids.end()){vid=vkeys.size();vids[vk]=vid;vkeys.push_back(vk);int w=0;for(int a=0;a<12;a++)w+=((vk>>(4*a))&15)*vc[a];vweights.push_back(w%6);}else vid=vi->second;uint32_t count=r32(f);for(uint32_t t=0;t<count;t++){auto pk=r32(f),co=r32(f);int w=(vweights[vid]+monweight(pk))%6;if(baseweight<0)baseweight=w;else if(w!=baseweight)throw std::runtime_error("input column is not mu6 homogeneous");terms.emplace_back(vid,pk,co);}}
  auto&reps=j<ns0?shifts:tshifts;for(size_t si=0;si<reps.size();si++){if((baseweight+monweight(reps[si]))%6!=weight)continue;if(j>=ns0){if(selectedGroup>=0&&selectedGroup!=int(j-ns0))throw std::runtime_error("multiple target groups in one weight");selectedGroup=j-ns0;}
   auto col=std::make_unique<Col>();col->reserve(terms.size()*2);uint32_t cidx=cols.size();sourcekeys.push_back(j<ns0?source*shifts.size()+si:1000000+(j-ns0)*tshifts.size()+si);for(auto[vid,pk,co]:terms){uint64_t rk=(uint64_t(vid)<<24)|(pk+reps[si]);auto ri=rids.find(rk);uint32_t r;if(ri==rids.end()){r=rowkeys.size();rowkeys.push_back(rk);rids[rk]=r;rows.emplace_back();}else r=ri->second;(*col)[r]=co;rows[r].insert(cidx);entries++;}cols.push_back(std::move(col));}
 }
 nt=cols.size()-ns;if(selectedGroup<0||nt!=tshifts.size())throw std::runtime_error("target group shape mismatch");nt0=1;std::cout<<"MU6_BLOCK weight "<<weight<<" original_target "<<selectedGroup<<" multiplier_weight0_degree "<<targetdegree<<std::endl;
 std::cout<<"SCALAR_ANSATZ_LOADED degree "<<degree<<" sources "<<ns<<" rows "<<rows.size()<<" entries "<<entries<<" seconds "<<seconds()<<std::endl;
 std::vector<uint64_t>versions(cols.size(),0);using Item=std::tuple<uint64_t,uint64_t,uint32_t,uint64_t,uint32_t>;std::priority_queue<Item,std::vector<Item>,std::greater<Item>>heap;
 auto best=[&](uint32_t j){uint64_t score=UINT64_MAX,key=UINT64_MAX;uint32_t rbest=UINT32_MAX;for(auto[r,a]:*cols[j]){uint64_t cost=(cols[j]->size()-1)*(rows[r].size()-1);if(std::tie(cost,rowkeys[r])<std::tie(score,key)){score=cost;key=rowkeys[r];rbest=r;}}return Item(score,versions[j],j,key,rbest);};auto enqueue=[&](uint32_t j){if(j<ns&&cols[j]&&!cols[j]->empty())heap.push(best(j));};for(uint32_t j=0;j<ns;j++)enqueue(j);
 std::vector<std::tuple<uint32_t,uint64_t,uint32_t>>pivots;uint64_t updates=0,products=0;std::string reason="NO_SOURCE_PIVOTS";double start=seconds();
 while(!heap.empty()){
  if(seconds()-start>budget){reason="TIME_BUDGET";break;}
  auto item=heap.top();heap.pop();auto[cost,ver,j,key,r]=item;if(!cols[j]||versions[j]!=ver)continue;auto fresh=best(j);if(fresh!=item){if(std::get<0>(fresh)!=UINT64_MAX)heap.push(fresh);continue;}
  auto pivot=std::move(cols[j]);uint32_t co=pivot->at(r);uint64_t iv=power(co,p-2,p);if(co!=1)for(auto&[rr,a]:*pivot)a=uint64_t(a)*iv%p;
  std::vector<uint32_t>other;for(auto k:rows[r])if(k!=j)other.push_back(k);for(auto[rr,a]:*pivot)rows[rr].erase(j);versions[j]++;
  for(auto k:other){if(!cols[k])continue;auto&col=*cols[k];uint64_t factor=col.at(r);for(auto[rr,a]:*pivot){uint32_t product=factor*a%p;products++;auto it=col.find(rr);if(it==col.end()){if(product){col[rr]=p-product;rows[rr].insert(k);}}else{uint32_t value=it->second>=product?it->second-product:it->second+p-product;if(value)it->second=value;else{col.erase(it);rows[rr].erase(k);}}}versions[k]++;updates++;enqueue(k);}
  pivots.emplace_back(sourcekeys[j],rowkeys[r],co);bool zero=true;for(uint32_t k=ns;k<ns+nt;k++)if(!cols[k]->empty())zero=false;if(zero){reason="ALL_TARGETS_ZERO";break;}
  if(pivots.size()%100==0){std::cout<<"SCALAR_PIVOTS "<<pivots.size()<<" targets";for(uint32_t k=ns;k<ns+nt;k++)std::cout<<" "<<cols[k]->size();std::cout<<" products "<<products<<" seconds "<<seconds()<<std::endl;}
 }
 std::vector<std::vector<std::vector<uint32_t>>> kernels(nt0);
 for(uint32_t group=0;group<nt0;group++){
  struct Basis{Col col;std::vector<uint32_t> combination;};std::unordered_map<uint32_t,Basis> base;
  for(uint32_t a=0;a<tshifts.size();a++){Col col=*cols[ns+group*tshifts.size()+a];std::vector<uint32_t> combo(tshifts.size(),0);combo[a]=1;bool stored=false;
   while(!col.empty()){auto lead=std::min_element(col.begin(),col.end(),[&](auto&aa,auto&bb){return rowkeys[aa.first]<rowkeys[bb.first];});uint32_t r=lead->first,factor=lead->second;auto it=base.find(r);
    if(it==base.end()){auto iv=power(factor,p-2,p);for(auto&[rr,c]:col)c=uint64_t(c)*iv%p;for(auto&c:combo)c=uint64_t(c)*iv%p;base.emplace(r,Basis{std::move(col),std::move(combo)});stored=true;break;}
    for(auto[rr,c]:it->second.col){uint32_t value=uint64_t(factor)*c%p;auto old=col.find(rr);if(old==col.end()){if(value)col[rr]=p-value;}else{uint32_t next=old->second>=value?old->second-value:old->second+p-value;if(next)old->second=next;else col.erase(old);}}
    for(size_t j=0;j<combo.size();j++){uint32_t value=uint64_t(factor)*it->second.combination[j]%p;combo[j]=combo[j]>=value?combo[j]-value:combo[j]+p-value;}
   }
   if(!stored&&col.empty()&&!combo.empty()){bool nonzero=false;for(auto c:combo)if(c)nonzero=true;if(nonzero)kernels[group].push_back(combo);}
  }
  std::cout<<"LOCALIZED_TARGET_KERNEL "<<group<<" dimension "<<kernels[group].size()<<std::endl;
 }
 std::ofstream kout(std::string(argv[2])+"_multiplier_kernels.txt");kout<<p<<" "<<nt0<<" "<<tshifts.size()<<"\n";for(auto m:tshifts)kout<<m<<" ";kout<<"\n";for(auto&ker:kernels){kout<<ker.size()<<"\n";for(auto&v:ker){for(auto c:v)kout<<c<<" ";kout<<"\n";}}
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");seq<<p<<" "<<pivots.size()<<"\n";for(auto[c,r,a]:pivots)seq<<c<<" "<<r<<" "<<a<<"\n";std::ofstream vm(std::string(argv[2])+"_vrows.txt");for(size_t i=0;i<vkeys.size();i++)vm<<i<<" "<<vkeys[i]<<"\n";
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"GF_POLYNOMIAL_COEFFICIENT_ANSATZ_DISCOVERY_NOT_QQ_PROOF\",\"degree\":"<<degree<<",\"reason\":\""<<reason<<"\",\"pivots\":"<<pivots.size()<<",\"target_rows\":[";for(uint32_t k=ns;k<ns+nt;k++){if(k>ns)report<<",";report<<cols[k]->size();}report<<"],\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"SCALAR_ANSATZ_FINAL "<<reason<<" pivots "<<pivots.size()<<" targets";for(uint32_t k=ns;k<ns+nt;k++)std::cout<<" "<<cols[k]->size();std::cout<<" seconds "<<seconds()<<std::endl;
 return 0;}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
