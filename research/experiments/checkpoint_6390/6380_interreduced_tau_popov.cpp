// Tail interreduction with cached basis leading terms.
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
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static fmpz_mpoly_ctx_t CTX;
struct Pol{fmpz_mpoly_t p;Pol(){fmpz_mpoly_init(p,CTX);}Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);}Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);}~Pol(){fmpz_mpoly_clear(p,CTX);}Pol&operator=(const Pol&a){fmpz_mpoly_set(p,a.p,CTX);return *this;}Pol&operator=(Pol&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;}};
using Col=std::unordered_map<uint64_t,Pol>;
static std::vector<Pol> SF;
static std::vector<std::string> SN={"k","tau","tau-2","tau-4","k^2-k*tau+2*k+1","k-1","k+1"};
bool split_sunit(const Pol&p,Pol&scalar,std::vector<int64_t>&powers){
 if(fmpz_mpoly_is_zero(p.p,CTX))return false;
 Pol rem=p;powers.assign(SF.size(),0);
 for(size_t i=0;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);powers[i]++;}}
 if(fmpz_mpoly_degree_si(rem.p,1,CTX)>0||fmpz_mpoly_degree_si(rem.p,2,CTX)>0)return false;scalar=std::move(rem);return true;
}
bool is_sunit(const Pol&p){Pol q;std::vector<int64_t>e;return split_sunit(p,q,e);}
static std::set<std::string> INVERTED_K;
static const char* KN[3]={"k","tau","unused"};
void note_inverted_k(const Pol&p){
 Pol c;std::vector<int64_t>e;if(!split_sunit(p,c,e))throw std::runtime_error("inverted coefficient outside QQ(k) times explicit tau factors");
 if(fmpz_mpoly_degree_si(c.p,0,CTX)<=0)return;
 Pol primitive;fmpz_mpoly_primitive_part(primitive.p,c.p,CTX);fmpz_t lead;fmpz_init(lead);fmpz_mpoly_get_term_coeff_fmpz(lead,primitive.p,0,CTX);if(fmpz_sgn(lead)<0)fmpz_mpoly_neg(primitive.p,primitive.p,CTX);fmpz_clear(lead);
 char*text=fmpz_mpoly_get_str_pretty(primitive.p,KN,CTX);INVERTED_K.insert(text);flint_free(text);
}
struct Unit{Pol kn,kd;std::vector<int64_t>powers;Unit():powers(SF.size(),0){fmpz_mpoly_one(kn.p,CTX);fmpz_mpoly_one(kd.p,CTX);}void apply(const Pol&p,bool inverse){Pol coefficient;std::vector<int64_t>e;if(!split_sunit(p,coefficient,e))throw std::runtime_error("scale outside QQ(k) and explicit tau factor units");Pol product;if(inverse){fmpz_mpoly_mul(product.p,kd.p,coefficient.p,CTX);kd=std::move(product);}else{fmpz_mpoly_mul(product.p,kn.p,coefficient.p,CTX);kn=std::move(product);}Pol g;if(!fmpz_mpoly_gcd(g.p,kn.p,kd.p,CTX))throw std::runtime_error("coefficient unit normalization failed");Pol n,d;if(!fmpz_mpoly_divides(n.p,kn.p,g.p,CTX)||!fmpz_mpoly_divides(d.p,kd.p,g.p,CTX))throw std::runtime_error("coefficient unit gcd division failed");kn=std::move(n);kd=std::move(d);fmpz_t lead;fmpz_init(lead);fmpz_mpoly_get_term_coeff_fmpz(lead,kd.p,0,CTX);if(fmpz_sgn(lead)<0){fmpz_mpoly_neg(kn.p,kn.p,CTX);fmpz_mpoly_neg(kd.p,kd.p,CTX);}fmpz_clear(lead);for(size_t i=0;i<e.size();i++)powers[i]+=(inverse?-1:1)*e[i];}};
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short raw source");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short raw source");return x;}
bool nz(const Pol&a){return !fmpz_mpoly_is_zero(a.p,CTX);}bool one(const Pol&a){return fmpz_mpoly_is_one(a.p,CTX);}Pol mul(const Pol&a,const Pol&b){Pol c;fmpz_mpoly_mul(c.p,a.p,b.p,CTX);return c;}Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failure");return c;}Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact unit division");return c;}
void primitive(Col&c,Unit*u){
 if(c.empty())return;Pol h;fmpz_mpoly_term_content(h.p,c.begin()->second.p,CTX);
 for(auto&[r,p]:c){if(one(h))break;Pol q;fmpz_mpoly_term_content(q.p,p.p,CTX);h=gcdp(h,q);}
 if(!one(h)){note_inverted_k(h);if(u)u->apply(h,true);for(auto&[r,p]:c)p=divexact(p,h);}
 Pol coefficient_content;slong variables[1]={1};if(!fmpz_mpoly_content_vars(coefficient_content.p,c.begin()->second.p,variables,1,CTX))throw std::runtime_error("coefficient content computation failed");
 if(fmpz_mpoly_degree_si(coefficient_content.p,1,CTX)>0||fmpz_mpoly_degree_si(coefficient_content.p,2,CTX)>0)throw std::runtime_error("coefficient content not solely k");
 for(auto&[r,p]:c){if(one(coefficient_content))break;coefficient_content=gcdp(coefficient_content,p);}
 if(!one(coefficient_content)){note_inverted_k(coefficient_content);if(u)u->apply(coefficient_content,true);for(auto&[r,p]:c)p=divexact(p,coefficient_content);}
 Pol common,rem=c.begin()->second;fmpz_mpoly_one(common.p,CTX);
 for(size_t i=2;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);common=mul(common,SF[i]);}}
 for(auto&[r,p]:c){if(one(common))break;common=gcdp(common,p);}
 if(!one(common)){note_inverted_k(common);if(u)u->apply(common,true);for(auto&[r,p]:c)p=divexact(p,common);}
}
#include <map>
#include <functional>
#include <sstream>
struct Entry{uint32_t key;Col col;};
struct Lead{uint64_t row=0;slong degree=-1;Pol coefficient;};
Lead leading(const Col&col){
 Lead out;const Pol*chosen=nullptr;
 for(const auto&[r,p]:col){slong d=fmpz_mpoly_degree_si(p.p,1,CTX);if(d>out.degree||(d==out.degree&&r>out.row)){out.degree=d;out.row=r;chosen=&p;}}
 if(!chosen)return out;fmpz_t c;fmpz_init(c);
 for(slong i=0;i<fmpz_mpoly_length(chosen->p,CTX);i++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,chosen->p,i,CTX);if(e[2])throw std::runtime_error("unused module variable");if(e[1]!=(ulong)out.degree)continue;e[1]=0;fmpz_mpoly_get_term_coeff_fmpz(c,chosen->p,i,CTX);fmpz_mpoly_set_coeff_fmpz_ui(out.coefficient.p,c,e,CTX);}
 fmpz_clear(c);if(!nz(out.coefficient))throw std::runtime_error("zero leading coefficient");return out;
}
void column_reduce(Col&cur,const Col&base,const Lead&lc,const Lead&lb,Unit*u){
 if(lc.row!=lb.row||lc.degree<lb.degree)throw std::runtime_error("invalid module reduction");
 Pol g=gcdp(lc.coefficient,lb.coefficient),a=divexact(lc.coefficient,g),b=divexact(lb.coefficient,g);
 if(!one(b)){if(u)u->apply(b,false);for(auto&[r,p]:cur)p=mul(p,b);}
 Pol shift;ulong e[3]={0,(ulong)(lc.degree-lb.degree),0};fmpz_t c;fmpz_init_set_ui(c,1);fmpz_mpoly_set_coeff_fmpz_ui(shift.p,c,e,CTX);fmpz_clear(c);Pol multiplier=mul(a,shift);
 for(const auto&[r,p]:base){Pol v=mul(multiplier,p);auto it=cur.find(r);if(it==cur.end()){fmpz_mpoly_neg(v.p,v.p,CTX);if(nz(v))cur.emplace(r,std::move(v));}else{fmpz_mpoly_sub(it->second.p,it->second.p,v.p,CTX);if(!nz(it->second))cur.erase(it);}}
 primitive(cur,u);
 if(!cur.empty()){Lead n=leading(cur);if(std::make_pair(n.degree,n.row)>=std::make_pair(lc.degree,lc.row))throw std::runtime_error("leading term did not decrease");}
}
std::string pt(const Pol&p){char*s=fmpz_mpoly_get_str_pretty(p.p,KN,CTX);std::string t(s);flint_free(s);return t;}
std::string uj(const Unit&u){std::ostringstream f;f<<"{\"coefficient_k_numerator\":\""<<pt(u.kn)<<"\",\"coefficient_k_denominator\":\""<<pt(u.kd)<<"\",\"factor_powers\":[";for(size_t i=0;i<u.powers.size();i++)f<<(i?",":"")<<u.powers[i];f<<"]}";return f.str();}
void snapshot(const std::string&path,const std::vector<const Entry*>&src,const std::vector<Entry>&targets){
 std::ofstream f(path,std::ios::binary);auto w32=[&](uint32_t x){f.write((char*)&x,4);};auto w64=[&](uint64_t x){f.write((char*)&x,8);};w32(0x4153344D);w32(0);w32(src.size());w32(targets.size());
 auto column=[&](const Entry&item){w32(item.key);w32(item.col.size());std::vector<uint64_t>rows;for(auto&[r,p]:item.col)rows.push_back(r);std::sort(rows.begin(),rows.end());fmpz_t c;fmpz_init(c);for(uint64_t r:rows){const Pol&p=item.col.at(r);w64(r);w32(fmpz_mpoly_length(p.p,CTX));for(slong i=0;i<fmpz_mpoly_length(p.p,CTX);i++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,p.p,i,CTX);if(e[2]||e[0]>UINT32_MAX||e[1]>UINT32_MAX)throw std::runtime_error("snapshot exponent overflow");fmpz_mpoly_get_term_coeff_fmpz(c,p.p,i,CTX);char*s=fmpz_get_str(nullptr,10,c);std::string text(s);flint_free(s);w32(e[0]);w32(e[1]);w32(text.size());f.write(text.data(),text.size());}}fmpz_clear(c);};
 for(const Entry*p:src)column(*p);for(const Entry&p:targets)column(p);if(!f)throw std::runtime_error("snapshot write failed");
}
// Reduce non-leading components as well, keeping the distinct leading positions.
// This removes the large unreduced triangular tails of a weak Popov basis.
void reduce_component(Col&cur,const Col&base,const Lead&lc,const Lead&lb){
 Lead original=leading(cur);Pol g=gcdp(lc.coefficient,lb.coefficient),a=divexact(lc.coefficient,g),b=divexact(lb.coefficient,g);
 if(!one(b))for(auto&[r,p]:cur)p=mul(p,b);
 Pol shift;ulong e[3]={0,(ulong)(lc.degree-lb.degree),0};fmpz_t c;fmpz_init_set_ui(c,1);fmpz_mpoly_set_coeff_fmpz_ui(shift.p,c,e,CTX);fmpz_clear(c);Pol multiplier=mul(a,shift);
 for(const auto&[r,p]:base){Pol v=mul(multiplier,p);auto it=cur.find(r);if(it==cur.end()){fmpz_mpoly_neg(v.p,v.p,CTX);if(nz(v))cur.emplace(r,std::move(v));}else{fmpz_mpoly_sub(it->second.p,it->second.p,v.p,CTX);if(!nz(it->second))cur.erase(it);}}
 primitive(cur,nullptr);
 if(cur.empty())throw std::runtime_error("independent basis column vanished in tail reduction");
 auto it=cur.find(lc.row);if(it!=cur.end()&&fmpz_mpoly_degree_si(it->second.p,1,CTX)>=lc.degree)throw std::runtime_error("tail component degree did not decrease");
 Lead next=leading(cur);if(std::make_pair(next.degree,next.row)>std::make_pair(original.degree,original.row))throw std::runtime_error("tail reduction increased module leading term");
}
bool interreduce(std::map<uint64_t,std::unique_ptr<Entry>>&basis,const std::function<bool()>&out_of_time,uint64_t&steps){
 bool changed=true;
 while(changed){changed=false;std::map<uint64_t,Lead>cached;for(const auto&[r,p]:basis)cached.emplace(r,leading(p->col));
  std::vector<std::pair<std::pair<slong,uint64_t>,uint64_t>>order;
  for(const auto&[r,p]:basis){Lead l=leading(p->col);order.push_back({{l.degree,l.row},r});}std::sort(order.begin(),order.end());
  for(const auto&item:order){uint64_t own=item.second;Col&cur=basis.at(own)->col;
   while(true){
    if(out_of_time())return false;
    slong degree=-1;uint64_t row=0;const Entry*base=nullptr;const Lead*lb=nullptr;
    for(const auto&[r,p]:cur){if(r==own)continue;auto it=basis.find(r);if(it==basis.end())continue;slong d=fmpz_mpoly_degree_si(p.p,1,CTX);const Lead&l=cached.at(r);if(d<l.degree)continue;if(d>degree||(d==degree&&r>row)){degree=d;row=r;base=it->second.get();lb=&l;}}
    if(!base)break;Col component;component.emplace(row,cur.at(row));Lead lc=leading(component);reduce_component(cur,base->col,lc,*lb);cached.at(own)=leading(cur);steps++;changed=true;
    if(leading(cur).row!=own)throw std::runtime_error("tail reduction changed basis leading position");
   }
  }
 }
 return true;
}

int main(int argc,char**argv){try{
 if(argc<5){std::cerr<<"raw outprefix seconds surface|k2 [max_cover_power]\n";return 2;}
 auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::string mode=argv[4],prefix=argv[2];bool fixed=mode=="k2";if(!fixed&&mode!="surface")throw std::runtime_error("bad coefficient mode");int maxpower=argc>5?std::stoi(argv[5]):3;if(maxpower<0||maxpower>8)throw std::runtime_error("bad cover power bound");
 fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);if(fixed)SN={"k","tau","tau-2","tau-4","2*tau-9"};for(const auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),KN,CTX))throw std::runtime_error("factor parse failed");SF.push_back(std::move(p));}
 std::ifstream input(argv[1],std::ios::binary);uint32_t magic=r32(input);if(magic!=0x4153344B&&magic!=0x4153344D)throw std::runtime_error("bad module magic");r32(input);uint32_t ns=r32(input),nt=r32(input);if(!ns||!nt)throw std::runtime_error("empty dimensions");std::vector<Entry>columns;std::set<uint32_t>keys;fmpz_t c;fmpz_init(c);
 for(uint32_t j=0;j<ns+nt;j++){Entry item;item.key=r32(input);if(!keys.insert(item.key).second)throw std::runtime_error("duplicate key");uint32_t nr=r32(input);for(uint32_t q=0;q<nr;q++){uint64_t row=r64(input);uint32_t nn=r32(input);Pol p;for(uint32_t a=0;a<nn;a++){uint32_t ex=r32(input),et;if(magic==0x4153344B){if(ex>>16)throw std::runtime_error("bad packed exponent");et=ex>>8;ex&=255;}else et=r32(input);uint32_t nc=r32(input);std::string text(nc,0);input.read(text.data(),nc);if(!input||fmpz_set_str(c,text.c_str(),10))throw std::runtime_error("bad coefficient");ulong e[3]={ex,et,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,c,e,CTX);}if((uint32_t)fmpz_mpoly_length(p.p,CTX)!=nn||!nz(p)||!item.col.emplace(row,std::move(p)).second)throw std::runtime_error("duplicate or zero term/row");}columns.push_back(std::move(item));}
 if(input.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra input");fmpz_clear(c);std::vector<Entry>targets;for(uint32_t j=ns;j<ns+nt;j++)targets.push_back(std::move(columns[j]));columns.resize(ns);
 std::cout<<"EXACT_TAU_MODULE_LOADED "<<ns<<" sources "<<nt<<" targets seconds "<<sec()<<std::endl;
 uint64_t reduction_limit=argc>6?std::stoull(argv[6]):UINT64_MAX;std::map<uint64_t,std::unique_ptr<Entry>>basis;std::unique_ptr<Entry>current;uint32_t next=0;uint64_t reductions=0,tail_reductions=0;bool partial=false;std::string stop="ALL_SOURCE_COLUMNS_PROCESSED";
 while(next<ns){
  current=std::make_unique<Entry>(std::move(columns[next++]));primitive(current->col,nullptr);
  while(!current->col.empty()){
   if(sec()>=budget){partial=true;stop="TIME_LIMIT_SOURCE_WEAK_POPOV_PARTIAL";break;}
   Lead lc=leading(current->col);auto it=basis.find(lc.row);if(it==basis.end()){basis[lc.row]=std::move(current);break;}
   Lead lb=leading(it->second->col);if(lc.degree<lb.degree){std::swap(current,it->second);lc=leading(current->col);lb=leading(it->second->col);}
   column_reduce(current->col,it->second->col,lc,lb,nullptr);reductions++;if(reductions>=reduction_limit){partial=true;stop="REDUCTION_LIMIT_SOURCE_WEAK_POPOV_PARTIAL";break;}
   if(reductions%100==0)std::cout<<"EXACT_TAU_COLUMN_REDUCTIONS "<<reductions<<" processed "<<next<<" basis "<<basis.size()<<" seconds "<<sec()<<std::endl;
  }
  if(partial)break;current.reset();if(!interreduce(basis,[&](){return sec()>=budget;},tail_reductions)){partial=true;stop="TIME_LIMIT_SOURCE_INTERREDUCTION_PARTIAL";break;}
  if(next%25==0){uint64_t terms=0;slong d=0;for(auto&[r,p]:basis)for(auto&[s,q]:p->col){terms+=fmpz_mpoly_length(q.p,CTX);d=std::max(d,fmpz_mpoly_degree_si(q.p,1,CTX));}std::cout<<"EXACT_TAU_SOURCE_PROGRESS "<<next<<"/"<<ns<<" basis "<<basis.size()<<" tail_reductions "<<tail_reductions<<" tau_degree "<<d<<" terms "<<terms<<" seconds "<<sec()<<std::endl;if(terms>6000000){partial=true;stop="TERM_LIMIT_SOURCE_WEAK_POPOV_PARTIAL";break;}}
 }
 bool complete=!partial&&next==ns;for(const auto&[r,p]:basis)if(leading(p->col).row!=r)throw std::runtime_error("basis leading position mismatch");
 auto source_denominators=INVERTED_K;std::vector<std::string>records;bool allzero=complete;
 if(complete){
  std::cout<<"EXACT_TAU_WEAK_POPOV_COMPLETE basis "<<basis.size()<<" reductions "<<reductions<<" seconds "<<sec()<<std::endl;
  Pol cover;fmpz_mpoly_one(cover.p,CTX);for(size_t i=fixed?1:0;i<SF.size();i++)cover=mul(cover,SF[i]);
  for(const Entry&target:targets){
   bool zero=false;int selected=-1;std::string accepted;uint64_t steps=0;
   for(int power=0;power<=maxpower;power++){
    if(sec()>=budget){partial=true;stop="TIME_LIMIT_TARGET_REDUCTION_PARTIAL";break;}
    Col value=target.col;Unit unit;for(int j=0;j<power;j++){for(auto&[r,p]:value)p=mul(p,cover);unit.apply(cover,false);}primitive(value,&unit);
    while(!value.empty()){
     if(sec()>=budget){partial=true;stop="TIME_LIMIT_TARGET_REDUCTION_PARTIAL";break;}
     Lead lt=leading(value);auto it=basis.find(lt.row);if(it==basis.end())break;Lead lb=leading(it->second->col);if(lt.degree<lb.degree)break;
     column_reduce(value,it->second->col,lt,lb,&unit);steps++;
    }
    std::cout<<"EXACT_TAU_TARGET_POWER key "<<target.key<<" power "<<power<<" zero "<<value.empty()<<" remainder_rows "<<value.size()<<" reductions "<<steps<<" seconds "<<sec()<<std::endl;
    if(partial)break;if(value.empty()){zero=true;selected=power;accepted=uj(unit);break;}
   }
   allzero=allzero&&zero;std::ostringstream record;record<<"{\"target_key\":"<<target.key<<",\"zero_remainder\":"<<(zero?"true":"false")<<",\"cover_power\":"<<selected<<",\"reductions\":"<<steps<<",\"exact_unit\":"<<(zero?accepted:"null")<<"}";records.push_back(record.str());if(partial)break;
  }
 }
 std::vector<const Entry*>saved;for(auto&[r,p]:basis)saved.push_back(p.get());if(current&&!current->col.empty())saved.push_back(current.get());for(uint32_t j=next;j<ns;j++)saved.push_back(&columns[j]);snapshot(prefix+"_module.bin",saved,targets);
 std::string status=partial?"PARTIAL_EXACT_TAU_COLUMN_REDUCTION_NO_TARGET_PROOF":allzero?"PASS_EXACT_TAU_WEAK_POPOV_ALL_TARGETS_ZERO_WITH_EXPLICIT_COEFFICIENT_UNITS":"INCONCLUSIVE_EXACT_TAU_WEAK_POPOV_NONZERO_TARGETS_WITH_BOUNDED_COVER_POWERS";
 std::ofstream report(prefix+"_report.json");report<<"{\"status\":\""<<status<<"\",\"mode\":\""<<mode<<"\",\"input_sources\":"<<ns<<",\"targets\":"<<nt<<",\"source_columns_processed\":"<<next<<",\"source_basis_count\":"<<basis.size()<<",\"all_sources_processed\":"<<(complete?"true":"false")<<",\"snapshot_sources\":"<<saved.size()<<",\"source_reductions\":"<<reductions<<",\"tail_reductions\":"<<tail_reductions<<",\"stop\":\""<<stop<<"\",\"all_targets_zero\":"<<(!partial&&allzero?"true":"false")<<",\"all_closed_k_coverage\":false,\"unit_factors\":[";
 for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<"\""<<SN[i]<<"\"";report<<"],\"source_inverted_coefficient_k_polynomials\":[";size_t kk=0;for(const auto&t:source_denominators)report<<(kk++?",":"")<<"\""<<t<<"\"";report<<"],\"all_inverted_coefficient_k_polynomials\":[";kk=0;for(const auto&t:INVERTED_K)report<<(kk++?",":"")<<"\""<<t<<"\"";report<<"],\"target_reports\":[";for(size_t i=0;i<records.size();i++)report<<(i?",":"")<<records[i];report<<"],\"seconds\":"<<sec()<<"}\n";
 std::cout<<status<<" basis "<<basis.size()<<" source_reductions "<<reductions<<" seconds "<<sec()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
