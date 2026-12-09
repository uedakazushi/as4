#include <algorithm>
#include <random>
#include <array>
#include <flint/nmod_mat.h>
#include <flint/flint.h>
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
int main(int argc,char**argv){try{if(argc<4)return 2;auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344D)throw std::runtime_error("bad magic");uint32_t p=r32(f),ns0=r32(f),nt0=r32(f);int degree=argc>4?std::stoi(argv[4]):1;if(degree<0||degree>1)throw std::runtime_error("source degree must be0or1");int weight=argc>6?std::stoi(argv[6]):0;std::vector<uint32_t> shifts;for(int d=0;d<=2;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++)shifts.push_back(a|(b<<8)|((d-a-b)<<16));int targetdegree=argc>5?std::stoi(argv[5]):2;auto monweight=[](uint32_t m){return(2*(m&255)+4*((m>>8)&255)+3*((m>>16)&255))%6;};std::vector<uint32_t> tshifts;for(int d=0;d<=targetdegree;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++){uint32_t m=a|(b<<8)|((d-a-b)<<16);if(monweight(m)==0)tshifts.push_back(m);}uint32_t ns=0,nt=0;double budget=std::stod(argv[3]);
 std::unordered_map<uint64_t,uint32_t> vids,rids;std::vector<uint64_t> vkeys,rowkeys;std::vector<int>vweights;std::vector<std::unique_ptr<Col>>cols;std::vector<std::unordered_set<uint32_t>>rows;std::vector<uint32_t> sourcekeys;uint64_t entries=0;int selectedGroup=-1;std::vector<int> targetgroups;int vc[12]={0,5,2,1,3,4,1,0,5,2,4,3};
 for(uint32_t j=0;j<ns0+nt0;j++){if(j==ns0)ns=cols.size();uint32_t source=r32(f),n=r32(f);std::vector<std::tuple<uint32_t,uint32_t,uint32_t>>terms;int baseweight=-1;
  for(uint32_t k=0;k<n;k++){uint64_t vk=r64(f);auto vi=vids.find(vk);uint32_t vid;if(vi==vids.end()){vid=vkeys.size();vids[vk]=vid;vkeys.push_back(vk);int w=0;for(int a=0;a<12;a++)w+=((vk>>(4*a))&15)*vc[a];vweights.push_back(w%6);}else vid=vi->second;uint32_t count=r32(f);for(uint32_t t=0;t<count;t++){auto pk=r32(f),co=r32(f);int w=(vweights[vid]+monweight(pk))%6;if(baseweight<0)baseweight=w;else if(w!=baseweight)throw std::runtime_error("input column is not mu6 homogeneous");terms.emplace_back(vid,pk,co);}}
  auto&reps=j<ns0?shifts:tshifts;for(size_t si=0;si<reps.size();si++){if(j<ns0&&source<200000&&int((reps[si]&255)+((reps[si]>>8)&255)+((reps[si]>>16)&255))>degree)continue;if((baseweight+monweight(reps[si]))%6!=weight)continue;if(j>=ns0){if(si==0)targetgroups.push_back(j-ns0);selectedGroup=j-ns0;}
   auto col=std::make_unique<Col>();col->reserve(terms.size()*2);uint32_t cidx=cols.size();sourcekeys.push_back(j<ns0?source*shifts.size()+si:1000000+(j-ns0)*tshifts.size()+si);for(auto[vid,pk,co]:terms){uint64_t rk=(uint64_t(vid)<<24)|(pk+reps[si]);auto ri=rids.find(rk);uint32_t r;if(ri==rids.end()){r=rowkeys.size();rowkeys.push_back(rk);rids[rk]=r;rows.emplace_back();}else r=ri->second;(*col)[r]=co;rows[r].insert(cidx);entries++;}cols.push_back(std::move(col));}
 }
 nt=cols.size()-ns;if(selectedGroup<0||nt!=targetgroups.size()*tshifts.size())throw std::runtime_error("target group shape mismatch");nt0=targetgroups.size();std::cout<<"MIXED_DEGREE raw_Pf_multiplier_degree "<<degree<<" proved_quadric_multiplier_degree 2"<<std::endl;std::cout<<"MU6_BLOCK weight "<<weight<<" original_target "<<selectedGroup<<" multiplier_weight0_degree "<<targetdegree<<std::endl;
 std::cout<<"SCALAR_ANSATZ_LOADED degree "<<degree<<" sources "<<ns<<" rows "<<rows.size()<<" entries "<<entries<<" seconds "<<seconds()<<std::endl;

 uint32_t nr=rows.size();rows.clear();rows.shrink_to_fit();uint32_t sample=std::min(nr,ns*3/2+64);std::mt19937_64 rng(3545+weight+6*degree);std::vector<std::array<uint32_t,3>>buckets(nr),multipliers(nr);for(uint32_t r=0;r<nr;r++)for(int a=0;a<3;a++){buckets[r][a]=rng()%sample;multipliers[r][a]=rng()%(p-1)+1;}
 nmod_mat_t M;nmod_mat_init(M,sample,ns+nt,p);for(uint32_t j=0;j<ns+nt;j++)for(auto[r,c]:*cols[j])for(int a=0;a<3;a++){uint32_t value=uint64_t(c)*multipliers[r][a]%p;auto&entry=nmod_mat_entry(M,buckets[r][a],j);entry+=value;if(entry>=p)entry-=p;}
 std::ofstream sketch(std::string(argv[2])+"_sketch_rows.txt");sketch<<p<<" "<<nr<<" "<<sample<<"\n";for(uint32_t r=0;r<nr;r++){sketch<<rowkeys[r];for(int a=0;a<3;a++)sketch<<" "<<buckets[r][a]<<" "<<multipliers[r][a];sketch<<"\n";}sketch.close();
 std::ofstream sm(std::string(argv[2])+"_source_shifts.txt");for(auto m:shifts)sm<<m<<" ";sm<<"\n";std::ofstream tg(std::string(argv[2])+"_target_groups.txt");for(auto g:targetgroups)tg<<g<<" ";tg<<"\n";
 nmod_mat_t ORIGINAL;nmod_mat_init_set(ORIGINAL,M);
 std::cout<<"DENSE_PROJECTION_READY "<<sample<<" "<<ns+nt<<" seconds "<<seconds()<<std::endl;flint_set_num_threads(1);slong rank=nmod_mat_rref(M);std::vector<uint32_t>pivot;std::vector<int32_t>pivotrow(ns+nt,-1);uint32_t c=0;for(slong i=0;i<rank;i++){while(c<ns+nt&&!nmod_mat_entry(M,i,c))c++;if(c==ns+nt)throw std::runtime_error("RREF pivot missing");pivot.push_back(c);pivotrow[c]=i;c++;}uint32_t srank=0;for(auto c:pivot)if(c<ns)srank++;std::cout<<"DENSE_PROJECTED_RANK source "<<srank<<" augmented "<<rank<<" free_target "<<nt-(rank-srank)<<" seconds "<<seconds()<<std::endl;
 nmod_mat_t TR;nmod_mat_init(TR,srank,sample,p);uint32_t cc=0;std::vector<uint32_t>sourcepivots;for(auto col:pivot)if(col<ns){sourcepivots.push_back(col);for(uint32_t r=0;r<sample;r++)nmod_mat_entry(TR,cc,r)=nmod_mat_entry(ORIGINAL,r,col);cc++;}slong rr=nmod_mat_rref(TR);if(rr!=srank)throw std::runtime_error("source square minor rank mismatch");std::vector<uint32_t>independentrows;uint32_t ccol=0;for(slong r=0;r<rr;r++){while(ccol<sample&&!nmod_mat_entry(TR,r,ccol))ccol++;independentrows.push_back(ccol++);}
 std::ofstream minor(std::string(argv[2])+"_square_selection.txt");minor<<p<<" "<<srank<<" "<<nt<<"\n";for(auto col:sourcepivots)minor<<sourcekeys[col]<<" ";minor<<"\n";for(auto r:independentrows)minor<<r<<" ";minor<<"\n";for(auto g:targetgroups)minor<<g<<" ";minor<<"\n";nmod_mat_clear(TR);nmod_mat_clear(ORIGINAL);
 uint32_t candidates=0,verified=0;std::ofstream witnesses(std::string(argv[2])+"_candidate_weights.txt");witnesses<<p<<" "<<weight<<" "<<selectedGroup<<" "<<shifts.size()<<" "<<tshifts.size()<<"\n";for(auto m:tshifts)witnesses<<m<<" ";witnesses<<"\n";
 for(uint32_t free=ns;free<ns+nt;free++)if(pivotrow[free]<0){candidates++;std::vector<uint32_t> coeff(ns+nt,0);coeff[free]=1;for(uint32_t i=0;i<pivot.size();i++){uint32_t value=nmod_mat_entry(M,i,free);coeff[pivot[i]]=value?p-value:0;}Col residual;for(uint32_t j=0;j<ns+nt;j++)if(coeff[j])for(auto[r,a]:*cols[j]){uint32_t val=uint64_t(coeff[j])*a%p;auto it=residual.find(r);if(it==residual.end()){if(val)residual[r]=val;}else{uint32_t next=it->second+val;if(next>=p)next-=p;if(next)it->second=next;else residual.erase(it);}}
  std::cout<<"PROJECTED_WITNESS "<<free-ns<<" full_residual_rows "<<residual.size()<<" H";for(uint32_t j=ns;j<ns+nt;j++)std::cout<<" "<<coeff[j];std::cout<<std::endl;
  witnesses<<"CANDIDATE "<<free-ns<<" RESIDUAL "<<residual.size()<<"\n";for(uint32_t j=ns;j<ns+nt;j++)witnesses<<coeff[j]<<" ";witnesses<<"\n";uint32_t nz=0;for(uint32_t j=0;j<ns;j++)if(coeff[j])nz++;witnesses<<nz<<"\n";for(uint32_t j=0;j<ns;j++)if(coeff[j])witnesses<<sourcekeys[j]<<" "<<coeff[j]<<"\n";if(residual.empty())verified++;
 }
 std::ofstream vm(std::string(argv[2])+"_vrows.txt");for(size_t i=0;i<vkeys.size();i++)vm<<i<<" "<<vkeys[i]<<"\n";std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\"GF_WEIGHT_BLOCK_PROJECTION_AND_FULL_COEFFICIENT_CHECK_NOT_QQ_PROOF\",\"weight\":"<<weight<<",\"source_coefficient_degree\":"<<degree<<",\"target_multiplier_degree\":"<<targetdegree<<",\"sources\":"<<ns<<",\"full_rows\":"<<nr<<",\"sampled_rows\":"<<sample<<",\"source_rank_projected\":"<<srank<<",\"augmented_rank_projected\":"<<rank<<",\"projected_target_relations\":"<<candidates<<",\"full_verified_target_relations\":"<<verified<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"DENSE_BLOCK_FINAL candidates "<<candidates<<" verified "<<verified<<" seconds "<<seconds()<<std::endl;nmod_mat_clear(M);return 0;}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
