#include <flint/fmpz.h>
#include <omp.h>
#include <sstream>
#include <zlib.h>
#include <flint/fmpz_mpoly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
static fmpz_mpoly_ctx_t CTX;
struct Pol { fmpz_mpoly_t p; Pol(){fmpz_mpoly_init(p,CTX);} Pol(const Pol&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);} Pol(Pol&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);} ~Pol(){fmpz_mpoly_clear(p,CTX);} Pol& operator=(const Pol&a){fmpz_mpoly_set(p,a.p,CTX);return *this;} Pol&operator=(Pol&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;} };
using Col=std::unordered_map<uint32_t,Pol>;
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
bool nz(const Pol&a){return !fmpz_mpoly_is_zero(a.p,CTX);} bool one(const Pol&a){return fmpz_mpoly_is_one(a.p,CTX);}
Pol mul(const Pol&a,const Pol&b){Pol c;slong na=fmpz_mpoly_length(a.p,CTX),nb=fmpz_mpoly_length(b.p,CTX);if(na&&nb&&(uint64_t)na*(uint64_t)nb>=1024){slong ea[3]={0,0,0},eb[3]={0,0,0};fmpz_mpoly_degrees_si(ea,a.p,CTX);fmpz_mpoly_degrees_si(eb,b.p,CTX);uint64_t box=1;bool bounded=true;for(int v=0;v<3;v++){uint64_t d=ea[v]+eb[v]+1;if(d>2000000ULL/box){bounded=false;break;}box*=d;}if(bounded&&(uint64_t)na*(uint64_t)nb>=4*box&&fmpz_mpoly_mul_dense(c.p,a.p,b.p,CTX))return c;}fmpz_mpoly_mul(c.p,a.p,b.p,CTX);return c;}
Pol gcdp(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_gcd(c.p,a.p,b.p,CTX))throw std::runtime_error("gcd failed");return c;}
Pol divexact(const Pol&a,const Pol&b){Pol c;if(!fmpz_mpoly_divides(c.p,a.p,b.p,CTX))throw std::runtime_error("nonexact division");return c;}
void primitive(Col&c){if(c.empty())return;Pol h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}
Pol column_content(const Col&c){Pol h;if(c.empty()){fmpz_mpoly_one(h.p,CTX);return h;}auto best=c.begin();for(auto i=c.begin();i!=c.end();++i)if(fmpz_mpoly_length(i->second.p,CTX)<fmpz_mpoly_length(best->second.p,CTX))best=i;h=best->second;for(auto&e:c){if(one(h))break;h=gcdp(h,e.second);}return h;}
int main(int argc,char**argv){try{
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B&&magic!=0x41533458)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f),m1=0,m2=0;if(magic==0x41533458){m1=r32(f);m2=r32(f);}if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={magic==0x41533458?m:m&255,magic==0x41533458?m1:(m>>8)&255,magic==0x41533458?m2:(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}


 if(nt)throw std::runtime_error("source replayer requires nt0");
 std::unordered_map<uint32_t,uint32_t> keyids;for(uint32_t j=0;j<ns;j++)keyids[keys[j]]=j;
 const char* names[3]={"x","y","z"};
 auto parsepoly=[&](const std::string&v){Pol a;if(fmpz_mpoly_set_str_pretty(a.p,v.c_str(),names,CTX))throw std::runtime_error("bad operation polynomial");if(!nz(a))throw std::runtime_error("zero operation factor");return a;};
 auto fields=[](const std::string&line){std::vector<std::string>v;std::istringstream in(line);std::string part;while(std::getline(in,part,'\t'))v.push_back(part);return v;};
 std::ifstream op(argv[2]);if(!op)throw std::runtime_error("cannot open exact operation certificate");std::string line;uint64_t pivots=0,rowdivs=0,coldivs=0,duplicates=0;
 bool pending=false;
 while(pending||std::getline(op,line)){
  pending=false;
  if(line.empty())continue;auto a=fields(line);if(a.empty())continue;
  if(a[0]=="ROW"){
   if(a.size()!=3)throw std::runtime_error("bad ROW certificate");uint64_t rk=std::stoull(a[1]);uint32_t r=ids.at(rk);Pol h=parsepoly(a[2]);for(auto j:rows[r])cols[j]->at(r)=divexact(cols[j]->at(r),h);rowdivs++;
  }else if(a[0]=="COL"){
   std::vector<uint32_t> group_columns;std::vector<Pol> factors;std::unordered_set<uint32_t> seen;bool independent=true;
   while(true){
    if(a.size()!=3)throw std::runtime_error("bad COL certificate");uint32_t j=keyids.at(std::stoul(a[1]));if(!cols[j]||cols[j]->empty())throw std::runtime_error("COL references missing source");Pol h=parsepoly(a[2]);group_columns.push_back(j);factors.push_back(std::move(h));if(!seen.insert(j).second)independent=false;
    if(!std::getline(op,line))break;
    auto next=fields(line);if(next.empty()||next[0]!="COL"){pending=true;break;}a=std::move(next);
   }
   // Normalizations of distinct source columns commute exactly. Repeated
   // keys force serial order; no row adjacency or map topology is mutated.
   #pragma omp parallel for schedule(dynamic,1) num_threads(3) if(independent)
   for(slong k=0;k<(slong)group_columns.size();k++){uint32_t j=group_columns[k];for(auto&[r,v]:*cols[j])v=divexact(v,factors[k]);}
   coldivs+=group_columns.size();
  }else if(a[0]=="PIVOT"){
   if(a.size()!=3)throw std::runtime_error("bad PIVOT certificate");uint32_t pr=ids.at(std::stoull(a[1]));Pol p=parsepoly(a[2]);if(!std::getline(op,line))throw std::runtime_error("missing SOURCE after PIVOT");auto b=fields(line);if(b.size()!=2||b[0]!="SOURCE")throw std::runtime_error("bad SOURCE certificate");uint32_t pc=keyids.at(std::stoul(b[1]));if(!cols[pc]||!cols[pc]->count(pr)||!fmpz_mpoly_equal(cols[pc]->at(pr).p,p.p,CTX))throw std::runtime_error("PIVOT coefficient mismatch");Col&pivot=*cols[pc];std::vector<uint32_t>affected(rows[pr].begin(),rows[pr].end());
   #pragma omp parallel for schedule(dynamic,1) num_threads(3)
   for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc)continue;Col&c=*cols[j];Pol aa=c.at(pr),g=gcdp(p,aa),p1=divexact(p,g),a1=divexact(aa,g);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);for(auto&[r,v]:pivot){Pol vv=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(vv.p,vv.p,CTX);if(nz(vv))c.emplace(r,std::move(vv));}else{fmpz_mpoly_sub(it->second.p,it->second.p,vv.p,CTX);if(!nz(it->second))c.erase(it);}}if(c.count(pr))throw std::runtime_error("certified pivot failed to eliminate row");}
   cols[pc].reset();for(auto&rr:rows)rr.clear();for(uint32_t j=0;j<ns;j++)if(cols[j])for(auto&[r,v]:*cols[j])rows[r].insert(j);pivots++;std::cout<<"EXACT_CERTIFICATE_PIVOT_REPLAY "<<pivots<<" seconds "<<seconds()<<std::endl;
  }else if(a[0]=="DUPLICATE"){
   if(a.size()!=4)throw std::runtime_error("bad DUPLICATE certificate");uint32_t j=keyids.at(std::stoul(a[1])),k=keyids.at(std::stoul(a[2]));int sign=std::stoi(a[3]);if(j==k||(sign!=1&&sign!=-1)||!cols[j]||!cols[k]||cols[j]->empty()||cols[j]->size()!=cols[k]->size())throw std::runtime_error("invalid duplicate references");Pol negative;
   for(auto&[r,v]:*cols[j]){auto it=cols[k]->find(r);if(it==cols[k]->end())throw std::runtime_error("duplicate row support mismatch");if(sign==1){if(!fmpz_mpoly_equal(v.p,it->second.p,CTX))throw std::runtime_error("false positive duplicate");}else{fmpz_mpoly_neg(negative.p,it->second.p,CTX);if(!fmpz_mpoly_equal(v.p,negative.p,CTX))throw std::runtime_error("false negative duplicate");}}
   for(auto&[r,v]:*cols[j])rows[r].erase(j);cols[j].reset();duplicates++;
  }else throw std::runtime_error("unknown certificate operation");
 }
 uint32_t active=0;uint64_t terms=0;for(auto&c:cols)if(c&&!c->empty()){active++;for(auto&[r,v]:*c)terms+=fmpz_mpoly_length(v.p,CTX);}
 std::string status=active?"PASS_EXACT_PARTIAL_OPERATION_REPLAY_ONLY_NO_FULL_RANK_UPPER":"PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE";
 if(argc>4&&active){gzFile out=gzopen(argv[4],"wb1");if(!out)throw std::runtime_error("cannot open partial replay state");auto wr=[&](const char*s,size_t n){if(gzwrite(out,s,n)!=(int)n)throw std::runtime_error("state write failure");};auto w32=[&](uint32_t v){wr((char*)&v,4);};auto w64=[&](uint64_t v){wr((char*)&v,8);};w32(0x41533458);w32(0);w32(active);w32(0);
  for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){w32(keys[j]);w32(cols[j]->size());for(auto&[r,v]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(v.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,v.p,k,CTX);for(int q=0;q<3;q++){if(e[q]>UINT32_MAX)throw std::runtime_error("exponent overflow");w32(e[q]);}fmpz_mpoly_get_term_coeff_fmpz(tmp,v.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coefficient(cs);flint_free(cs);w32(coefficient.size());wr(coefficient.data(),coefficient.size());}}}if(gzclose(out)!=Z_OK)throw std::runtime_error("state close failed");
 }
 std::ofstream report(argv[3]);report<<"{\"status\":\""<<status<<"\",\"initial_sources\":"<<ns<<",\"exact_generic_pivots\":"<<pivots<<",\"exact_row_divisions\":"<<rowdivs<<",\"exact_column_divisions\":"<<coldivs<<",\"exact_duplicate_relations\":"<<duplicates<<",\"nonzero_residual_source_columns\":"<<active<<",\"remaining_integer_terms\":"<<terms<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<status<<" "<<pivots<<" "<<active<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
