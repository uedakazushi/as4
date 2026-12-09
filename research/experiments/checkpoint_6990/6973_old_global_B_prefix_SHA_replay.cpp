#include "6973_sha256_stream.hpp"
// WORK ONLY: localization at the nine explicitly listed GLOBAL coefficient factors; H and Href excluded by formal786.
// Only these factors and nonzero rational constants may be divided; target multipliers are tracked.
// WORK ONLY: same exact unit-column operations and target scales as6308.
// Pivot choice minimizes product of polynomial-term masses instead of support counts.
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <mutex>
#include <exception>
#include <omp.h>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static fmpz_mpoly_ctx_t CTX;
struct Pol{fmpz_mpoly_t p;Pol(){fmpz_mpoly_init(p,CTX);}Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);}Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);}~Pol(){fmpz_mpoly_clear(p,CTX);}Pol&operator=(const Pol&a){fmpz_mpoly_set(p,a.p,CTX);return *this;}Pol&operator=(Pol&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;}};
using Col=std::unordered_map<uint32_t,Pol>;
static std::vector<Pol> SF;
static const std::vector<std::string> SN={"k","tau","tau-2","tau-4","k^2-k*tau+2*k+1","k-1","k+1","(k+5)*tau-6*k+6","(5*k+1)*tau+6*k-6"};
bool split_sunit(const Pol&p,Pol&scalar,std::vector<int64_t>&powers){
 if(fmpz_mpoly_is_zero(p.p,CTX))return false;
 Pol rem=p;powers.assign(SF.size(),0);
 for(size_t i=0;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);powers[i]++;}}
 if(!fmpz_mpoly_is_fmpz(rem.p,CTX))return false;scalar=std::move(rem);return true;
}
bool is_sunit(const Pol&p){Pol q;std::vector<int64_t>e;return split_sunit(p,q,e);}
struct Unit{fmpq_t c;std::vector<int64_t>powers;Unit():powers(SF.size(),0){fmpq_init(c);fmpq_one(c);}~Unit(){fmpq_clear(c);}void apply(const Pol&p,bool inverse){Pol scalar;std::vector<int64_t>e;if(!split_sunit(p,scalar,e))throw std::runtime_error("scale outside explicit known-curve unit set");fmpz_t z;fmpz_init(z);ulong ee[3]={0,0,0};fmpz_mpoly_get_coeff_fmpz_ui(z,scalar.p,ee,CTX);fmpq_t q;fmpq_init(q);fmpq_set_fmpz(q,z);if(inverse)fmpq_div(c,c,q);else fmpq_mul(c,c,q);for(size_t i=0;i<e.size();i++)powers[i]+=(inverse?-1:1)*e[i];fmpq_clear(q);fmpz_clear(z);}};
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short raw source");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short raw source");return x;}
bool nz(const Pol&a){return !fmpz_mpoly_is_zero(a.p,CTX);}bool one(const Pol&a){return fmpz_mpoly_is_one(a.p,CTX);}Pol mul(const Pol&a,const Pol&b){Pol c;fmpz_mpoly_mul(c.p,a.p,b.p,CTX);return c;}Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failure");return c;}Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact unit division");return c;}
void primitive(Col&c,Unit*u){
 if(c.empty())return;Pol h;fmpz_mpoly_term_content(h.p,c.begin()->second.p,CTX);
 for(auto&[r,p]:c){if(one(h))break;Pol q;fmpz_mpoly_term_content(q.p,p.p,CTX);h=gcdp(h,q);}
 if(!one(h)){if(u)u->apply(h,true);for(auto&[r,p]:c)p=divexact(p,h);}
 Pol common,rem=c.begin()->second;fmpz_mpoly_one(common.p,CTX);
 for(size_t i=1;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);common=mul(common,SF[i]);}}
 for(auto&[r,p]:c){if(one(common))break;common=gcdp(common,p);}
 if(!one(common)){if(u)u->apply(common,true);for(auto&[r,p]:c)p=divexact(p,common);}
}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"raw_source outprefix seconds [prescribed_unit_pivots]\n";return 2;}auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream input(argv[1],std::ios::binary);if(r32(input)!=0x4153344B)throw std::runtime_error("bad raw source magic");r32(input);uint32_t ns=r32(input),nt=r32(input);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);const char*names[3]={"k","tau","unused"};for(const auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),names,CTX))throw std::runtime_error("unit factor parse failed");SF.push_back(std::move(p));}fmpz_t integer;fmpz_init(integer);std::vector<std::unique_ptr<Col>>cols;std::vector<std::unique_ptr<Unit>>scales;std::vector<uint32_t>keys;std::unordered_map<uint32_t,uint32_t>sourcepos;std::vector<uint64_t>wordkeys;std::unordered_map<uint64_t,uint32_t>rowid;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(input));if(j<ns)sourcepos[keys.back()]=j;auto col=std::make_unique<Col>();uint32_t count=r32(input);for(uint32_t t=0;t<count;t++){uint64_t word=r64(input);uint32_t r;if(rowid.count(word))r=rowid.at(word);else{r=wordkeys.size();rowid[word]=r;wordkeys.push_back(word);rows.emplace_back();}uint32_t nn=r32(input);Pol p;for(uint32_t a=0;a<nn;a++){uint32_t ex=r32(input),len=r32(input);if(ex>>16)throw std::runtime_error("source not two parameter");std::string text(len,0);input.read(text.data(),len);if(!input||fmpz_set_str(integer,text.c_str(),10))throw std::runtime_error("invalid source integer");ulong ee[3]={ex&255,(ex>>8)&255,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,integer,ee,CTX);}if(nz(p)){col->emplace(r,std::move(p));rows[r].insert(j);}}cols.push_back(std::move(col));scales.push_back(j<ns?nullptr:std::make_unique<Unit>());}
 if(input.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra raw source data");for(uint32_t j=0;j<cols.size();j++)primitive(*cols[j],scales[j].get());std::cout<<"LOADED_ORIGINAL_ALL_SOURCE "<<ns<<" targets "<<nt<<" rows "<<rows.size()<<" seconds "<<elapsed()<<std::endl;
 bool prescribed=argc>4;std::ifstream sequence;uint32_t expected=0;if(prescribed){sequence.open(argv[4]);uint32_t ignored;sequence>>ignored>>expected;if(!sequence)throw std::runtime_error("invalid prescribed prefix");}std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string stop="NO_MORE_UNIT_PIVOTS";
 while(elapsed()<budget){if(prescribed&&pivots.size()==expected){stop="PRESCRIBED_PREFIX_COMPLETE";break;}uint32_t pc=0,pr=0;bool found=false;
  if(prescribed){uint32_t sk;uint64_t wk;sequence>>sk>>wk;if(!sequence||!sourcepos.count(sk)||!rowid.count(wk))throw std::runtime_error("bad prescribed pivot index");pc=sourcepos.at(sk);pr=rowid.at(wk);found=true;}
  else{std::vector<uint64_t>cw(cols.size(),0),rw(rows.size(),0);for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,p]:*cols[j]){uint64_t weight=fmpz_mpoly_length(p.p,CTX);cw[j]+=weight;rw[r]+=weight;}std::tuple<uint64_t,size_t,uint32_t,uint64_t>best;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,p]:*cols[j]){auto score=std::make_tuple((cw[j]-1)*(rw[r]-1),cols[j]->size(),keys[j],wordkeys[r]);if((!found||score<best)&&is_sunit(p)){found=true;best=score;pc=j;pr=r;}}}
  if(!found)break;if(!cols[pc]||!cols[pc]->count(pr)||!is_sunit(cols[pc]->at(pr)))throw std::runtime_error("prescribed pivot outside known-curve unit set");Col&pivot=*cols[pc];Pol p=pivot.at(pr);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  std::exception_ptr update_error;std::mutex update_error_mutex;
  #pragma omp parallel for num_threads(4) schedule(dynamic,1)
  for(long ai=0;ai<(long)affected.size();ai++){uint32_t j=affected[ai];if(j==pc)continue;try{Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1)){if(scales[j])scales[j]->apply(p1,false);for(auto&[r,v]:c)v=mul(v,p1);}for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);}}}if(c.count(pr))throw std::runtime_error("pivot row did not eliminate");primitive(c,scales[j].get());}catch(...){std::lock_guard<std::mutex>lock(update_error_mutex);if(!update_error)update_error=std::current_exception();}}
  if(update_error)std::rethrow_exception(update_error);
  pivots.emplace_back(keys[pc],wordkeys[pr]);cols[pc].reset();for(auto&r:rows)r.clear();for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,v]:*cols[j])rows[r].insert(j);if(pivots.size()%25==0){size_t terms=0;slong degree=0;std::cout<<"VERIFIED_UNIT_PREFIX "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,v]:*cols[j]){terms+=fmpz_mpoly_length(v.p,CTX);degree=std::max(degree,fmpz_mpoly_total_degree_si(v.p,CTX));}}std::cout<<" target_terms "<<terms<<" degree "<<degree<<" seconds "<<elapsed()<<std::endl;if(terms>2000000||degree>160){stop="SIZE_LIMIT_PARTIAL_VALID_PREFIX";break;}}
  if(elapsed()>=budget)stop="TIME_LIMIT_PARTIAL_VALID_PREFIX";
 }
 if(prescribed&&pivots.size()!=expected)throw std::runtime_error("prescribed prefix incomplete");std::vector<uint32_t>active;std::unordered_set<uint64_t>remainingrows;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())active.push_back(j);uint32_t active_sources=active.size();for(uint32_t j=ns;j<cols.size();j++)active.push_back(j);std::string prefix=argv[2];As4Sha256Buffer sha_buffer;std::ostream out(&sha_buffer);auto w32=[&](uint32_t x){out.write((char*)&x,4);};auto w64=[&](uint64_t x){out.write((char*)&x,8);};w32(0x4153344B);w32(0);w32(active_sources);w32(nt);
 for(uint32_t j:active){Col&c=*cols[j];w32(keys[j]);w32(c.size());std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,p]:c)order.emplace_back(wordkeys[r],r);std::sort(order.begin(),order.end());for(auto [word,r]:order){remainingrows.insert(word);Pol&p=c.at(r);w64(word);slong len=fmpz_mpoly_length(p.p,CTX);w32(len);for(slong a=0;a<len;a++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,p.p,a,CTX);if(ex[0]>255||ex[1]>255||ex[2])throw std::runtime_error("residual exponent overflow");fmpz_mpoly_get_term_coeff_fmpz(integer,p.p,a,CTX);char*str=fmpz_get_str(nullptr,10,integer);std::string text(str);flint_free(str);w32(ex[0]|(ex[1]<<8));w32(text.size());out.write(text.data(),text.size());}}}out.flush();if(!out)throw std::runtime_error("residual SHA output failure");{auto sha=sha_buffer.finish();std::ofstream hashreport(prefix+"_full_raw_sha.json");hashreport<<"{\"status\":\"PRESCRIBED_PREFIX_RAW_SHA_CANDIDATE_ONLY_PENDING_OLD_CACHE_MATCH\",\"raw_bytes\":"<<sha_buffer.bytes<<",\"raw_sha256\":\""<<sha<<"\"}\n";}
 std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\n";for(auto [source,row]:pivots)pv<<source<<" "<<row<<"\n";std::ofstream report(prefix+"_report.json");
 report<<"{\"status\":\"PASS_EXACT_EXPLICIT_KNOWN_CURVE_UNIT_PREFIX_ONLY_NOT_LINEAR_NECESSITY\",\"initial_sources\":"<<ns<<",\"targets\":"<<nt<<",\"unit_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active_sources<<",\"residual_rows\":"<<remainingrows.size()<<",\"stop\":\""<<stop<<"\",\"unit_factors\":[";
 for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<"\""<<SN[i]<<"\"";
 report<<"],\"target_unit_scales\":[";
 for(uint32_t j=ns;j<cols.size();j++){if(j>ns)report<<",";char*text=fmpq_get_str(nullptr,10,scales[j]->c);report<<"{\"key\":"<<keys[j]<<",\"QQscalar\":\""<<text<<"\",\"factor_powers\":[";for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<scales[j]->powers[i];report<<"]}";flint_free(text);}
 report<<"],\"seconds\":"<<elapsed()<<"}\n";
 std::cout<<"PASS_EXACT_EXPLICIT_KNOWN_CURVE_UNIT_PREFIX_ONLY_NOT_LINEAR_NECESSITY pivots "<<pivots.size()<<" residual_sources "<<active_sources<<" rows "<<remainingrows.size()<<" stop "<<stop<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
