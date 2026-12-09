// Independent columns update in parallel; row adjacency is rebuilt after the barrier; inverse-log insertion is locked.
// Dense fmpz_poly backend for the EXACT same one-variable rational-field column elimination.
// Exact gcd optimization: if current positive-leading gcd candidate divides next entry, keep it.
// Fixed original k=2. The serialized variable k is ORIGINAL TAU; second variable unused.
// Known units are original tau, tau-2,tau-4,2tau-9. EVERY other inverse polynomial logged.
// WORK ONLY: coefficient field QQ(k), tau polynomial localization at listed known tau factors.
// Every polynomial in k actually inverted by ANY source or target normalization is recorded.
// Target rational k coefficient unit and signed known-factor powers are tracked separately.
// WORK ONLY: localization at the seven explicitly listed known-curve factors.
// Only these factors and nonzero rational constants may be divided; target multipliers are tracked.
// WORK ONLY: same exact unit-column operations and target scales as6308.
// Pivot choice minimizes product of polynomial-term masses instead of support counts.
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <atomic>
#include <omp.h>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <flint/fmpz_poly.h>
// All serialized polynomials depend only on k = original tau.
// Sparse term numbering is preserved for exact old/new binary comparisons.
static slong up_terms(const fmpz_poly_t p){slong n=0;for(slong i=0;i<fmpz_poly_length(p);i++)if(!fmpz_is_zero(p->coeffs+i))n++;return n;}
static slong up_exponent(const fmpz_poly_t p,slong at){for(slong i=fmpz_poly_degree(p);i>=0;i--)if(!fmpz_is_zero(p->coeffs+i)){if(!at)return i;at--;}throw std::runtime_error("invalid sparse term index");}
static void up_exp(ulong*e,const fmpz_poly_t p,slong at){e[0]=up_exponent(p,at);e[1]=e[2]=0;}
static void up_term_coeff(fmpz_t c,const fmpz_poly_t p,slong at){fmpz_poly_get_coeff_fmpz(c,p,up_exponent(p,at));}
static slong up_degree(const fmpz_poly_t p,int variable){return fmpz_poly_is_zero(p)?-1:variable==0?fmpz_poly_degree(p):0;}
static void up_get_coeff(fmpz_t c,const fmpz_poly_t p,const ulong*e){if(e[1]||e[2]){fmpz_zero(c);return;}fmpz_poly_get_coeff_fmpz(c,p,e[0]);}
static void up_set_coeff(fmpz_poly_t p,const fmpz_t c,const ulong*e){if(e[1]||e[2])throw std::runtime_error("univariate backend rejects an active second parameter");fmpz_poly_set_coeff_fmpz(p,e[0],c);}
static int up_pretty(fmpz_poly_t p,const char*s){
 std::string t(s);fmpz_poly_zero(p);
 if(t=="k"){fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="k-2"){fmpz_poly_set_coeff_si(p,0,-2);fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="k-4"){fmpz_poly_set_coeff_si(p,0,-4);fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="2*k-9"){fmpz_poly_set_coeff_si(p,0,-9);fmpz_poly_set_coeff_si(p,1,2);}
 else throw std::runtime_error("unexpected explicit unit factor in univariate backend");
 return 0;
}
#define fmpz_mpoly_init(p,c) fmpz_poly_init(p)
#define fmpz_mpoly_clear(p,c) fmpz_poly_clear(p)
#define fmpz_mpoly_set(p,q,c) fmpz_poly_set(p,q)
#define fmpz_mpoly_swap(p,q,c) fmpz_poly_swap(p,q)
#define fmpz_mpoly_is_zero(p,c) fmpz_poly_is_zero(p)
#define fmpz_mpoly_is_one(p,c) fmpz_poly_is_one(p)
#define fmpz_mpoly_is_fmpz(p,c) (fmpz_poly_degree(p)<=0)
#define fmpz_mpoly_one(p,c) fmpz_poly_one(p)
#define fmpz_mpoly_mul(p,a,b,c) fmpz_poly_mul(p,a,b)
#define fmpz_mpoly_gcd(p,a,b,c) (fmpz_poly_gcd(p,a,b),1)
#define fmpz_mpoly_divides(p,a,b,c) fmpz_poly_divides(p,a,b)
#define fmpz_mpoly_neg(p,a,c) fmpz_poly_neg(p,a)
#define fmpz_mpoly_sub(p,a,b,c) fmpz_poly_sub(p,a,b)
#define fmpz_mpoly_primitive_part(p,a,c) fmpz_poly_primitive_part(p,a)
#define fmpz_mpoly_length(p,c) up_terms(p)
#define fmpz_mpoly_degree_si(p,v,c) up_degree(p,v)
#define fmpz_mpoly_total_degree_si(p,c) fmpz_poly_degree(p)
#define fmpz_mpoly_get_term_exp_ui(e,p,i,c) up_exp(e,p,i)
#define fmpz_mpoly_get_term_coeff_fmpz(z,p,i,c) up_term_coeff(z,p,i)
#define fmpz_mpoly_get_coeff_fmpz_ui(z,p,e,c) up_get_coeff(z,p,e)
#define fmpz_mpoly_set_coeff_fmpz_ui(p,z,e,c) up_set_coeff(p,z,e)
#define fmpz_mpoly_get_str_pretty(p,n,c) fmpz_poly_get_str_pretty(p,(n)[0])
#define fmpz_mpoly_set_str_pretty(p,s,n,c) up_pretty(p,s)

static fmpz_mpoly_ctx_t CTX;
struct Pol{fmpz_poly_t p;Pol(){fmpz_mpoly_init(p,CTX);}Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);}Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);}~Pol(){fmpz_mpoly_clear(p,CTX);}Pol&operator=(const Pol&a){fmpz_mpoly_set(p,a.p,CTX);return *this;}Pol&operator=(Pol&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;}};
using Col=std::unordered_map<uint32_t,Pol>;
static std::vector<Pol> SF;
static const std::vector<std::string> SN={"k","k-2","k-4","2*k-9"};
bool split_sunit(const Pol&p,Pol&scalar,std::vector<int64_t>&powers){
 if(fmpz_mpoly_is_zero(p.p,CTX))return false;
 Pol rem=p;powers.assign(SF.size(),0);
 for(size_t i=0;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);powers[i]++;}}
 if(fmpz_mpoly_degree_si(rem.p,1,CTX)>0||fmpz_mpoly_degree_si(rem.p,2,CTX)>0)return false;scalar=std::move(rem);return true;
}
bool is_sunit(const Pol&p){Pol q;std::vector<int64_t>e;return split_sunit(p,q,e);}
static std::set<std::string> INVERTED_K;
static std::mutex INVERSE_LOG_MUTEX;
static const char* KN[3]={"k","tau","unused"};
void note_inverted_k(const Pol&p){
 Pol c;std::vector<int64_t>e;if(!split_sunit(p,c,e))throw std::runtime_error("inverted coefficient outside QQ(k) times explicit tau factors");
 if(fmpz_mpoly_degree_si(c.p,0,CTX)<=0)return;
 Pol primitive;fmpz_mpoly_primitive_part(primitive.p,c.p,CTX);fmpz_t lead;fmpz_init(lead);fmpz_mpoly_get_term_coeff_fmpz(lead,primitive.p,0,CTX);if(fmpz_sgn(lead)<0)fmpz_mpoly_neg(primitive.p,primitive.p,CTX);fmpz_clear(lead);
 char*text=fmpz_mpoly_get_str_pretty(primitive.p,KN,CTX);{std::lock_guard<std::mutex>guard(INVERSE_LOG_MUTEX);INVERTED_K.insert(text);}flint_free(text);
}
struct Unit{Pol kn,kd;std::vector<int64_t>powers;Unit():powers(SF.size(),0){fmpz_mpoly_one(kn.p,CTX);fmpz_mpoly_one(kd.p,CTX);}void apply(const Pol&p,bool inverse){Pol coefficient;std::vector<int64_t>e;if(!split_sunit(p,coefficient,e))throw std::runtime_error("scale outside QQ(k) and explicit tau factor units");Pol product;if(inverse){fmpz_mpoly_mul(product.p,kd.p,coefficient.p,CTX);kd=std::move(product);}else{fmpz_mpoly_mul(product.p,kn.p,coefficient.p,CTX);kn=std::move(product);}Pol g;if(!fmpz_mpoly_gcd(g.p,kn.p,kd.p,CTX))throw std::runtime_error("coefficient unit normalization failed");Pol n,d;if(!fmpz_mpoly_divides(n.p,kn.p,g.p,CTX)||!fmpz_mpoly_divides(d.p,kd.p,g.p,CTX))throw std::runtime_error("coefficient unit gcd division failed");kn=std::move(n);kd=std::move(d);fmpz_t lead;fmpz_init(lead);fmpz_mpoly_get_term_coeff_fmpz(lead,kd.p,0,CTX);if(fmpz_sgn(lead)<0){fmpz_mpoly_neg(kn.p,kn.p,CTX);fmpz_mpoly_neg(kd.p,kd.p,CTX);}fmpz_clear(lead);for(size_t i=0;i<e.size();i++)powers[i]+=(inverse?-1:1)*e[i];}};
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short raw source");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short raw source");return x;}
bool nz(const Pol&a){return !fmpz_mpoly_is_zero(a.p,CTX);}bool one(const Pol&a){return fmpz_mpoly_is_one(a.p,CTX);}Pol mul(const Pol&a,const Pol&b){Pol c;fmpz_mpoly_mul(c.p,a.p,b.p,CTX);return c;}Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failure");return c;}Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact unit division");return c;}
void primitive(Col&c,Unit*u){
 if(c.empty())return;Pol h=c.begin()->second;
 if(fmpz_sgn(fmpz_poly_lead(h.p))<0)fmpz_poly_neg(h.p,h.p);
 for(auto&[r,p]:c){if(one(h))break;Pol quotient;if(!fmpz_poly_divides(quotient.p,p.p,h.p))h=gcdp(h,p);}
 if(!one(h)){note_inverted_k(h);if(u)u->apply(h,true);for(auto&[r,p]:c)p=divexact(p,h);}
}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"raw_source outprefix seconds [prescribed_unit_pivots]\n";return 2;}auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream input(argv[1],std::ios::binary);uint32_t magic=r32(input);if(magic!=0x4153344B&&magic!=0x4153344D)throw std::runtime_error("bad raw source magic");r32(input);uint32_t ns=r32(input),nt=r32(input);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);const char*names[3]={"k","tau","unused"};for(const auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),names,CTX))throw std::runtime_error("unit factor parse failed");SF.push_back(std::move(p));}fmpz_t integer;fmpz_init(integer);std::vector<std::unique_ptr<Col>>cols;std::vector<std::unique_ptr<Unit>>scales;std::vector<uint32_t>keys;std::unordered_map<uint32_t,uint32_t>sourcepos;std::vector<uint64_t>wordkeys;std::unordered_map<uint64_t,uint32_t>rowid;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(input));if(j<ns)sourcepos[keys.back()]=j;auto col=std::make_unique<Col>();uint32_t count=r32(input);for(uint32_t t=0;t<count;t++){uint64_t word=r64(input);uint32_t r;if(rowid.count(word))r=rowid.at(word);else{r=wordkeys.size();rowid[word]=r;wordkeys.push_back(word);rows.emplace_back();}uint32_t nn=r32(input);Pol p;for(uint32_t a=0;a<nn;a++){uint32_t ex=r32(input),et;if(magic==0x4153344B){if(ex>>16)throw std::runtime_error("bad packed exponent");et=ex>>8;ex&=255;}else et=r32(input);uint32_t len=r32(input);std::string text(len,0);input.read(text.data(),len);if(!input||fmpz_set_str(integer,text.c_str(),10))throw std::runtime_error("invalid source integer");ulong ee[3]={ex,et,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,integer,ee,CTX);}if(nz(p)){col->emplace(r,std::move(p));rows[r].insert(j);}}cols.push_back(std::move(col));scales.push_back(j<ns?nullptr:std::make_unique<Unit>());}
 if(input.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra raw source data");for(uint32_t j=0;j<cols.size();j++)primitive(*cols[j],scales[j].get());std::cout<<"LOADED_ORIGINAL_ALL_SOURCE "<<ns<<" targets "<<nt<<" rows "<<rows.size()<<" seconds "<<elapsed()<<std::endl;
 bool prescribed=argc>4;std::ifstream sequence;uint32_t expected=0;if(prescribed){sequence.open(argv[4]);uint32_t ignored;sequence>>ignored>>expected;if(!sequence)throw std::runtime_error("invalid prescribed prefix");}std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string stop="NO_MORE_UNIT_PIVOTS";
 while(elapsed()<budget){if(prescribed&&pivots.size()==expected){stop="PRESCRIBED_PREFIX_COMPLETE";break;}uint32_t pc=0,pr=0;bool found=false;
  if(prescribed){uint32_t sk;uint64_t wk;sequence>>sk>>wk;if(!sequence||!sourcepos.count(sk)||!rowid.count(wk))throw std::runtime_error("bad prescribed pivot index");pc=sourcepos.at(sk);pr=rowid.at(wk);found=true;}
  else{std::vector<uint64_t>cw(cols.size(),0),rw(rows.size(),0);for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,p]:*cols[j]){uint64_t weight=fmpz_mpoly_length(p.p,CTX);cw[j]+=weight;rw[r]+=weight;}std::tuple<uint64_t,size_t,uint32_t,uint64_t>best;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,p]:*cols[j]){auto score=std::make_tuple((cw[j]-1)*(rw[r]-1),cols[j]->size(),keys[j],wordkeys[r]);if((!found||score<best)&&is_sunit(p)){found=true;best=score;pc=j;pr=r;}}}
  if(!found)break;if(!cols[pc]||!cols[pc]->count(pr)||!is_sunit(cols[pc]->at(pr)))throw std::runtime_error("prescribed pivot outside known-curve unit set");Col&pivot=*cols[pc];Pol p=pivot.at(pr);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  std::atomic<bool>worker_failed(false);std::string worker_error;std::mutex worker_error_mutex;
  #pragma omp parallel for num_threads(4) schedule(dynamic,1)
  for(int ai=0;ai<(int)affected.size();ai++){if(worker_failed.load())continue;uint32_t j=affected[ai];try{if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1)){if(scales[j])scales[j]->apply(p1,false);for(auto&[r,v]:c)v=mul(v,p1);}for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));}}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);}}}if(c.count(pr))throw std::runtime_error("pivot row did not eliminate");primitive(c,scales[j].get());}catch(const std::exception&e){worker_failed.store(true);std::lock_guard<std::mutex>guard(worker_error_mutex);worker_error=e.what();}}
  if(worker_failed)throw std::runtime_error("parallel exact column update failed: "+worker_error);
  for(auto&row:rows)row.clear();for(uint32_t j=0;j<cols.size();j++)if(j!=pc&&cols[j])for(const auto&[r,v]:*cols[j])rows[r].insert(j);
  for(auto&[r,v]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],wordkeys[pr]);cols[pc].reset();if(pivots.size()%25==0){size_t terms=0;slong degree=0;std::cout<<"VERIFIED_UNIT_PREFIX "<<pivots.size()<<" target_rows";for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,v]:*cols[j]){terms+=fmpz_mpoly_length(v.p,CTX);degree=std::max(degree,fmpz_mpoly_total_degree_si(v.p,CTX));}}std::cout<<" target_terms "<<terms<<" degree "<<degree<<" seconds "<<elapsed()<<std::endl;if(terms>2000000||degree>160){stop="SIZE_LIMIT_PARTIAL_VALID_PREFIX";break;}}
  if(elapsed()>=budget)stop="TIME_LIMIT_PARTIAL_VALID_PREFIX";
 }
 if(prescribed&&pivots.size()!=expected)throw std::runtime_error("prescribed prefix incomplete");std::vector<uint32_t>active;std::unordered_set<uint64_t>remainingrows;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())active.push_back(j);uint32_t active_sources=active.size();for(uint32_t j=ns;j<cols.size();j++)active.push_back(j);std::string prefix=argv[2];std::ofstream out(prefix+"_residual.bin",std::ios::binary);auto w32=[&](uint32_t x){out.write((char*)&x,4);};auto w64=[&](uint64_t x){out.write((char*)&x,8);};w32(0x4153344D);w32(0);w32(active_sources);w32(nt);
 for(uint32_t j:active){Col&c=*cols[j];w32(keys[j]);w32(c.size());std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,p]:c)order.emplace_back(wordkeys[r],r);std::sort(order.begin(),order.end());for(auto [word,r]:order){remainingrows.insert(word);Pol&p=c.at(r);w64(word);slong len=fmpz_mpoly_length(p.p,CTX);w32(len);for(slong a=0;a<len;a++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,p.p,a,CTX);if(ex[0]>UINT32_MAX||ex[1]>UINT32_MAX||ex[2])throw std::runtime_error("residual exponent overflow");fmpz_mpoly_get_term_coeff_fmpz(integer,p.p,a,CTX);char*str=fmpz_get_str(nullptr,10,integer);std::string text(str);flint_free(str);w32(ex[0]);w32(ex[1]);w32(text.size());out.write(text.data(),text.size());}}}out.close();if(!out)throw std::runtime_error("residual output failure");
 std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\n";for(auto [source,row]:pivots)pv<<source<<" "<<row<<"\n";std::ofstream report(prefix+"_report.json");
 report<<"{\"status\":\"PASS_EXACT_ORIGINAL_K2_RATIONAL_TAU_FIELD_COLUMN_PREFIX_ONLY\",\"initial_sources\":"<<ns<<",\"targets\":"<<nt<<",\"unit_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active_sources<<",\"residual_rows\":"<<remainingrows.size()<<",\"stop\":\""<<stop<<"\",\"unit_factors\":[";
 for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<"\""<<SN[i]<<"\"";
 report<<"],\"target_unit_scales\":[";
 for(uint32_t j=ns;j<cols.size();j++){if(j>ns)report<<",";char*nn=fmpz_mpoly_get_str_pretty(scales[j]->kn.p,KN,CTX);char*dd=fmpz_mpoly_get_str_pretty(scales[j]->kd.p,KN,CTX);report<<"{\"key\":"<<keys[j]<<",\"coefficient_k_numerator\":\""<<nn<<"\",\"coefficient_k_denominator\":\""<<dd<<"\",\"factor_powers\":[";for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<scales[j]->powers[i];report<<"]}";flint_free(nn);flint_free(dd);}
 report<<"],\"inverted_coefficient_k_polynomials\":[";size_t kk=0;for(const auto&text:INVERTED_K)report<<(kk++?",":"")<<"\""<<text<<"\"";
 report<<"],\"coefficient_field\":\"QQ(original_tau)_serialized_as_k\",\"all_closed_k_coverage\":false,\"seconds\":"<<elapsed()<<"}\n";
 std::cout<<"PASS_EXACT_ORIGINAL_K2_RATIONAL_TAU_FIELD_COLUMN_PREFIX_ONLY pivots "<<pivots.size()<<" residual_sources "<<active_sources<<" rows "<<remainingrows.size()<<" stop "<<stop<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
