#include <flint/fmpq_mpoly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static fmpq_mpoly_ctx_t CTX;
struct Poly{fmpq_mpoly_t a;Poly(){fmpq_mpoly_init(a,CTX);}~Poly(){fmpq_mpoly_clear(a,CTX);}Poly(const Poly&o){fmpq_mpoly_init(a,CTX);fmpq_mpoly_set(a,o.a,CTX);}Poly(Poly&&o)noexcept{fmpq_mpoly_init(a,CTX);fmpq_mpoly_swap(a,o.a,CTX);}Poly&operator=(Poly&&o)noexcept{if(this!=&o)fmpq_mpoly_swap(a,o.a,CTX);return*this;}};
using Col=std::unordered_map<uint32_t,Poly>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
uint64_t power(uint64_t a,uint64_t b,uint64_t p){uint64_t c=1;for(;b;b>>=1,a=a*a%p)if(b&1)c=c*a%p;return c;}
int main(int argc,char**argv){try{if(argc<5){std::cerr<<"QQmatrix.bin GFpivots.txt output.json maxsteps\n";return 2;}auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533451)throw std::runtime_error("bad QQ matrix magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpq_mpoly_ctx_init(CTX,3,ORD_LEX);fmpq_t temp,co,iv;fmpq_init(temp);fmpq_init(co);fmpq_init(iv);
 std::vector<std::unique_ptr<Col>>cols;std::vector<std::unordered_set<uint32_t>>rows;std::unordered_map<uint64_t,uint32_t>rowids;std::unordered_map<uint32_t,uint32_t>sourceids;uint64_t entries=0;
 for(uint32_t j=0;j<ns+nt;j++){uint32_t key=r32(f),n=r32(f);sourceids[key]=j;auto col=std::make_unique<Col>();col->reserve(n*2);for(uint32_t k=0;k<n;k++){uint64_t vk=r64(f);auto found=rowids.find(vk);uint32_t r;if(found==rowids.end()){r=rows.size();rowids[vk]=r;rows.emplace_back();}else r=found->second;uint32_t m=r32(f);Poly q;for(uint32_t z=0;z<m;z++){uint32_t mon=r32(f);int64_t numerator=(int64_t)r64(f);uint64_t denominator=r64(f);fmpq_set_si(temp,numerator,denominator);ulong exps[3]={mon&255,(mon>>8)&255,(mon>>16)&255};fmpq_mpoly_set_coeff_fmpq_ui(q.a,temp,exps,CTX);}if(fmpq_mpoly_is_zero(q.a,CTX))throw std::runtime_error("zero stored coefficient");col->emplace(r,std::move(q));rows[r].insert(j);entries++;}cols.push_back(std::move(col));}
 std::cout<<"QQ_MATRIX_LOADED sources "<<ns<<" rows "<<rows.size()<<" entries "<<entries<<" seconds "<<seconds()<<std::endl;

 std::vector<uint32_t> origkeys(ns+nt);for(auto &it:sourceids)origkeys[it.second]=it.first;
 std::ofstream history(std::string(argv[3])+".history",std::ios::binary);
 auto hw32=[&](uint32_t v){history.write((char*)&v,4);};
 auto hwstr=[&](const std::string&v){hw32(v.size());history.write(v.data(),v.size());};
 auto hwpoly=[&](const auto&poly){slong len=fmpq_mpoly_length(poly,CTX);hw32(len);for(slong k=0;k<len;k++){ulong ex[3];fmpq_mpoly_get_term_exp_ui(ex,poly,k,CTX);if(ex[1]||ex[2])throw std::runtime_error("axis history not univariate");hw32(ex[0]);fmpq_mpoly_get_term_coeff_fmpq(temp,poly,k,CTX);char*str=fmpq_get_str(nullptr,10,temp);hwstr(str);flint_free(str);}};
 hw32(0x41533448);hw32(std::stoul(argv[4]));
 std::ifstream piv(argv[2]);uint32_t prime,total;piv>>prime>>total;uint32_t maximum=std::min(total,(uint32_t)std::stoul(argv[4])),done=0;uint64_t products=0;slong maxnum=0,maxden=0;
 for(uint32_t step=0;step<maximum;step++){uint32_t sk,expected;uint64_t rk;piv>>sk>>rk>>expected;uint32_t j=sourceids.at(sk),r=rowids.at(rk);if(!cols[j]||!fmpq_mpoly_is_fmpq(cols[j]->at(r).a,CTX))throw std::runtime_error("pivot is not a nonzero QQ constant");fmpq_mpoly_get_fmpq(co,cols[j]->at(r).a,CTX);if(fmpq_is_zero(co))throw std::runtime_error("zero QQ pivot");uint64_t denmod=fmpz_fdiv_ui(fmpq_denref(co),prime);if(!denmod)throw std::runtime_error("QQ pivot denominator divisible by discovery prime");uint64_t residue=fmpz_fdiv_ui(fmpq_numref(co),prime)*power(denmod,prime-2,prime)%prime;if(residue!=expected)throw std::runtime_error("exact QQ pivot disagrees with GF pivot");
  auto pivot=std::move(cols[j]);fmpq_inv(iv,co);if(!fmpq_is_one(co))for(auto&entry:*pivot)fmpq_mpoly_scalar_mul_fmpq(entry.second.a,entry.second.a,iv,CTX);std::vector<uint32_t>others;for(auto k:rows[r])if(k!=j)others.push_back(k);for(auto&entry:*pivot)rows[entry.first].erase(j);
  hw32(origkeys[j]);char*costr=fmpq_get_str(nullptr,10,co);hwstr(costr);flint_free(costr);hw32(others.size());
  for(auto k:others){if(!cols[k])throw std::runtime_error("history inactive other");auto&col=*cols[k];Poly factor(col.at(r));hw32(origkeys[k]);hwpoly(factor.a);for(auto&entry:*pivot){uint32_t rr=entry.first;Poly product;fmpq_mpoly_mul(product.a,factor.a,entry.second.a,CTX);products++;auto it=col.find(rr);if(it==col.end()){fmpq_mpoly_neg(product.a,product.a,CTX);if(!fmpq_mpoly_is_zero(product.a,CTX)){col.emplace(rr,std::move(product));rows[rr].insert(k);}}else{fmpq_mpoly_sub(it->second.a,it->second.a,product.a,CTX);if(fmpq_mpoly_is_zero(it->second.a,CTX)){col.erase(it);rows[rr].erase(k);}}}}
  done++;if(done%25==0||done==maximum){for(uint32_t k=ns;k<ns+nt;k++)for(auto&entry:*cols[k])for(slong a=0;a<fmpq_mpoly_length(entry.second.a,CTX);a++){fmpq_mpoly_get_term_coeff_fmpq(temp,entry.second.a,a,CTX);maxnum=std::max(maxnum,(slong)fmpz_bits(fmpq_numref(temp)));maxden=std::max(maxden,(slong)fmpz_bits(fmpq_denref(temp)));}std::cout<<"QQ_EXACT_PREFIX "<<done<<" targets";for(uint32_t k=ns;k<ns+nt;k++)std::cout<<" "<<cols[k]->size();std::cout<<" coefficient_bits "<<maxnum<<" "<<maxden<<" products "<<products<<" seconds "<<seconds()<<std::endl;}
 }
 history.close();std::cout<<"QQ_PREFIX_HISTORY_EXPORTED "<<done<<" seconds "<<seconds()<<std::endl;
 std::vector<uint32_t> allkeys(ns+nt);for(auto &it:sourceids)allkeys[it.second]=it.first;
 std::vector<uint64_t> allrows(rows.size());for(auto &it:rowids)allrows[it.second]=it.first;
 std::ofstream state(std::string(argv[3])+".state",std::ios::binary);auto w32=[&](uint32_t v){state.write((char*)&v,4);};auto w64=[&](uint64_t v){state.write((char*)&v,8);};
 uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;
 w32(0x41533453);w32(active);w32(nt);uint64_t exported=0;
 for(uint32_t j=0;j<ns+nt;j++)if(cols[j]){
  w32(allkeys[j]);w32(cols[j]->size());
  for(auto&entry:*cols[j]){
   w64(allrows[entry.first]);auto &poly=entry.second.a;slong len=fmpq_mpoly_length(poly,CTX);w32(len);
   for(slong k=0;k<len;k++){
    ulong ex[3];fmpq_mpoly_get_term_exp_ui(ex,poly,k,CTX);if(ex[1]||ex[2])throw std::runtime_error("not univariate axis state");w32(ex[0]);fmpq_mpoly_get_term_coeff_fmpq(temp,poly,k,CTX);
    char*str=fmpq_get_str(nullptr,10,temp);std::string co(str);flint_free(str);w32(co.size());state.write(co.data(),co.size());exported++;
   }
  }
 }
 state.close();std::cout<<"QQ_EXACT_RESIDUAL_EXPORTED "<<active<<" coefficients "<<exported<<" seconds "<<seconds()<<std::endl;
 bool zero=true;for(uint32_t k=ns;k<ns+nt;k++)if(!cols[k]->empty())zero=false;std::ofstream report(argv[3]);report<<"{\"status\":\""<<(zero?"PASS_EXACT_QQ_TARGET_IDENTITIES":"PASS_EXACT_QQ_PIVOT_PREFIX_ONLY_NOT_TARGET_PROOF")<<"\",\"pivots\":"<<done<<",\"coefficient_max_numerator_bits\":"<<maxnum<<",\"coefficient_max_denominator_bits\":"<<maxden<<",\"target_rows\":[";for(uint32_t k=ns;k<ns+nt;k++){if(k>ns)report<<",";report<<cols[k]->size();}report<<"],\"seconds\":"<<seconds()<<"}\n";std::cout<<"QQ_PREFIX_FINAL target_proof "<<zero<<" pivots "<<done<<" seconds "<<seconds()<<std::endl;fmpq_clear(temp);fmpq_clear(co);fmpq_clear(iv);return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
