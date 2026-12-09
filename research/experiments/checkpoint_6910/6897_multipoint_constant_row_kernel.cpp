#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/nmod_mat.h>
#include <array>
#include <algorithm>
#include <vector>
#include <map>
#include <unordered_map>
#include <fstream>
#include <iostream>
#include <memory>
#include <chrono>
#include <stdexcept>
#include "6761_gzip_streams.hpp"
static constexpr uint64_t P=1000000007;using Powers=std::array<int64_t,13>;
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short input");return x;}
uint64_t power(uint64_t a,uint64_t n){uint64_t out=1;while(n){if(n&1)out=out*a%P;a=a*a%P;n>>=1;}return out;}uint64_t signed_power(uint64_t a,int64_t n){if(n>=0)return power(a,n);return power(power(a,P-2),uint64_t(-(n+1))+1);}
struct Point{std::string name;uint64_t k,t;std::array<uint64_t,13>sf;std::array<uint64_t,256>kp,tp;};
struct Matrix{nmod_mat_t m;Matrix(size_t rows,size_t cols){nmod_mat_init(m,rows,cols,P);}~Matrix(){nmod_mat_clear(m);}};
int main(int argc,char**argv){try{if(argc!=4)return 2;auto started=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();};std::ifstream rowfile(argv[2]);size_t nr;rowfile>>nr;std::unordered_map<uint64_t,size_t>position;for(size_t i=0;i<nr;i++){uint64_t w;rowfile>>w;if(!rowfile||!position.emplace(w,i).second)throw std::runtime_error("word manifest");}
 std::vector<Point>points={{"k3_tau3",3,3},{"kminus2_tau3",P-2,3},{"kminus_half_tau3",(P-1)/2,3},{"k5_tau7",5,7},{"kminus2_tau5",P-2,5},{"kminus_half_tau5",(P-1)/2,5},{"k3_tauminus1",3,P-1},{"k3_tau1",3,1},{"k4_tau3",4,3}};
 for(auto&v:points){uint64_t k=v.k,t=v.t;v.sf={k,t,(t+P-2)%P,(t+P-4)%P,(k*k%P+P-k*t%P+2*k+1)%P,(k+P-1)%P,(k+1)%P,((k+5)%P*t%P+P-6*k%P+6)%P,((5*k+1)%P*t%P+6*k+P-6)%P,(k+P-2)%P,(2*k+P-1)%P,(k+P-8)%P,(8*k+P-1)%P};for(auto x:v.sf)if(!x)throw std::runtime_error("scan point outside declared SF13 base");v.kp[0]=v.tp[0]=1;for(size_t i=1;i<256;i++){v.kp[i]=v.kp[i-1]*k%P;v.tp[i]=v.tp[i-1]*t%P;}}
 As4GzipInput input(argv[1]);if(r32(input)!=0x41533456||r32(input)!=13)throw std::runtime_error("needV13");uint32_t ns=r32(input),nt=r32(input);std::vector<std::unique_ptr<Matrix>>matrices;for(size_t i=0;i<points.size();i++)matrices.push_back(std::make_unique<Matrix>(nr,ns+nt));std::map<Powers,std::vector<uint64_t>>cache;std::vector<bool>seen(nr,false);fmpq_t q;fmpq_init(q);fmpz_t z;fmpz_init(z);
 for(uint32_t j=0;j<ns+nt;j++){r32(input);uint32_t rows=r32(input);for(uint32_t r=0;r<rows;r++){uint64_t word=r64(input);if(!position.count(word))throw std::runtime_error("unknown word");size_t id=position.at(word);seen[id]=true;uint32_t nq=r32(input);std::string qs(nq,0);input.read(qs.data(),nq);if(!input||fmpq_set_str(q,qs.c_str(),10))throw std::runtime_error("QQ");fmpq_canonicalise(q);uint64_t den=fmpz_fdiv_ui(fmpq_denref(q),P);if(!den)throw std::runtime_error("bad prime QQdenominator");uint64_t scalar=fmpz_fdiv_ui(fmpq_numref(q),P)*power(den,P-2)%P;Powers e;input.read((char*)e.data(),13*sizeof(int64_t));if(!input)throw std::runtime_error("powers");auto it=cache.find(e);if(it==cache.end()){std::vector<uint64_t>values;for(auto&point:points){uint64_t value=1;for(size_t h=0;h<13;h++)value=value*signed_power(point.sf[h],e[h])%P;values.push_back(value);}it=cache.emplace(e,std::move(values)).first;}std::vector<uint64_t>values(points.size(),0);uint32_t nn=r32(input);for(uint32_t h=0;h<nn;h++){uint32_t ex=r32(input),nc=r32(input);std::string text(nc,0);input.read(text.data(),nc);if(!input||ex>>16||fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("integer coefficient");uint64_t co=fmpz_fdiv_ui(z,P);for(size_t point=0;point<points.size();point++){uint64_t term=co*points[point].kp[ex&255]%P*points[point].tp[ex>>8]%P;values[point]=(values[point]+term)%P;}}
 for(size_t point=0;point<points.size();point++)nmod_mat_entry(matrices[point]->m,id,j)=values[point]*scalar%P*it->second[point]%P;}
 if((j+1)%250==0)std::cout<<"MULTIPOINT_SOURCE_COLUMNS_EVALUATED "<<j+1<<" seconds "<<elapsed()<<std::endl;}
 if(input.peek()!=std::char_traits<char>::eof()||!std::all_of(seen.begin(),seen.end(),[](bool x){return x;}))throw std::runtime_error("trailing data/missing words");std::ofstream report(std::string(argv[3])+".json");report<<"{\"status\":\"FINITE_COEFFICIENT_POINT_SOURCE_AND_TARGET_RANK_DIAGNOSTICS_ONLY\",\"prime\":"<<P<<",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"rows\":"<<nr<<",\"points\":[";
 for(size_t i=0;i<points.size();i++){nmod_mat_t source;nmod_mat_window_init(source,matrices[i]->m,0,0,nr,ns);slong sr=nmod_mat_rank(source);nmod_mat_window_clear(source);slong ar=nmod_mat_rank(matrices[i]->m);if(i)report<<",";report<<"{\"name\":\""<<points[i].name<<"\",\"kappa_mod_p\":"<<points[i].k<<",\"tau_mod_p\":"<<points[i].t<<",\"source_rank\":"<<sr<<",\"augmented_rank\":"<<ar<<",\"target_span_diagnostic\":"<<(sr==ar?"true":"false")<<"}";std::cout<<"FINITE_POINT_RANK "<<points[i].name<<" source "<<sr<<" augmented "<<ar<<" seconds "<<elapsed()<<std::endl;}

 Matrix stacked(points.size()*(ns+nt),nr);for(size_t h=0;h<points.size();h++)for(size_t j=0;j<ns+nt;j++)for(size_t r=0;r<nr;r++)nmod_mat_entry(stacked.m,h*(ns+nt)+j,r)=nmod_mat_entry(matrices[h]->m,r,j);
 Matrix null(nr,nr);slong dim=nmod_mat_nullspace(null.m,stacked.m);std::ofstream kernel(std::string(argv[3])+"_constant_kernel.txt");kernel<<nr<<" "<<dim<<"\n";for(slong j=0;j<dim;j++){for(size_t r=0;r<nr;r++)kernel<<(r?" ":"")<<nmod_mat_entry(null.m,r,j);kernel<<"\n";}std::cout<<"FINITE_MULTI_POINT_CONSTANT_COEFFICIENT_ROW_KERNEL_DIM "<<dim<<" seconds "<<elapsed()<<std::endl;
 report<<"],\"finite_stacked_constant_row_kernel_dimension\":"<<dim<<",\"seconds\":"<<elapsed()<<",\"scope\":\"Finite characteristic rank diagnostics only. Not char0 upper bounds, membership proofs, nonmembership proofs or classification.\"}\n";return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
