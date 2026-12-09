#include <flint/fmpz.h>
#include <omp.h>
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
 if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::ifstream f(argv[1],std::ios::binary);uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B&&magic!=0x41533458)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);std::vector<std::unique_ptr<Col>>cols;std::vector<uint32_t>keys;std::vector<uint64_t>vkeys;std::unordered_map<uint64_t,uint32_t>ids;std::vector<std::unordered_set<uint32_t>>rows;
 for(uint32_t j=0;j<ns+nt;j++){keys.push_back(r32(f));uint32_t n=r32(f);auto c=std::make_unique<Col>();for(uint32_t k=0;k<n;k++){uint64_t key=r64(f);uint32_t row;if(ids.count(key))row=ids.at(key);else{row=vkeys.size();ids[key]=row;vkeys.push_back(key);rows.emplace_back();}uint32_t nn=r32(f);Pol a;for(uint32_t z=0;z<nn;z++){uint32_t m=r32(f),m1=0,m2=0;if(magic==0x41533458){m1=r32(f);m2=r32(f);}if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={magic==0x41533458?m:m&255,magic==0x41533458?m1:(m>>8)&255,magic==0x41533458?m2:(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);}if(nz(a)){c->emplace(row,std::move(a));rows[row].insert(j);}}cols.push_back(std::move(c));}

 std::ofstream operations(std::string(argv[2])+"_operations.txt");const char*names[3]={"x","y","z"};
 auto logpoly=[&](const char*kind,uint64_t key,const Pol&h){char*ss=fmpz_mpoly_get_str_pretty(h.p,names,CTX);operations<<kind<<"\t"<<key<<"\t"<<ss<<"\n";flint_free(ss);};
 // Targets are deliberately excluded. No vacuous nt=0 target-stop condition.
 for(uint32_t j=ns;j<cols.size();j++){for(auto&[r,a]:*cols[j])rows[r].erase(j);cols[j].reset();}cols.resize(ns);keys.resize(ns);nt=0;
 size_t rownorms=0,colnorms=0;
 auto normalize_column=[&](uint32_t j){if(cols[j]->empty())return;Pol h=column_content(*cols[j]);if(!one(h)){logpoly("COL",keys[j],h);for(auto&[r,a]:*cols[j])a=divexact(a,h);colnorms++;}};
 auto normalize_all_rows=[&](){
 std::vector<std::unique_ptr<Pol>> row_factors(rows.size());
 #pragma omp parallel for schedule(dynamic,1) num_threads(3)
 for(slong rr=0;rr<(slong)rows.size();rr++){uint32_t r=(uint32_t)rr;Pol h;bool first=true;std::vector<uint32_t>order(rows[r].begin(),rows[r].end());std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return fmpz_mpoly_length(cols[a]->at(r).p,CTX)<fmpz_mpoly_length(cols[b]->at(r).p,CTX);});for(auto j:order){if(first){h=cols[j]->at(r);first=false;}else h=gcdp(h,cols[j]->at(r));if(one(h))break;}if(!first&&!one(h)){for(auto j:order)cols[j]->at(r)=divexact(cols[j]->at(r),h);row_factors[r]=std::make_unique<Pol>(std::move(h));}}
 for(uint32_t r=0;r<rows.size();r++)if(row_factors[r]){logpoly("ROW",vkeys[r],*row_factors[r]);rownorms++;}
 std::vector<std::unique_ptr<Pol>> factors(ns);
 #pragma omp parallel for schedule(dynamic,1) num_threads(3)
 for(slong jj=0;jj<(slong)ns;jj++){uint32_t j=(uint32_t)jj;if(cols[j]&&!cols[j]->empty()){Pol h=column_content(*cols[j]);if(!one(h)){for(auto&[r,a]:*cols[j])a=divexact(a,h);factors[j]=std::make_unique<Pol>(std::move(h));}}}
 for(uint32_t j=0;j<ns;j++)if(factors[j]){logpoly("COL",keys[j],*factors[j]);colnorms++;}
 };normalize_all_rows();
 uint64_t exact_duplicate_count=0;
 auto deduplicate_columns=[&](){
 const ulong prime=1000000007;std::unordered_map<uint64_t,std::vector<uint32_t>>buckets;std::vector<int>signs(ns,1);std::vector<std::tuple<uint32_t,uint32_t,int>>duplicates;uint64_t totalterms=0,droppedterms=0;size_t distinct=0,zeros=0,rejections=0;
 auto mix=[](uint64_t&h,uint64_t a){h^=a;h*=1099511628211ULL;};
 for(uint32_t j=0;j<ns;j++){
  if(!cols[j])continue;Col&c=*cols[j];if(c.empty()){zeros++;continue;}std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,a]:c)order.emplace_back(vkeys[r],r);std::sort(order.begin(),order.end());fmpz_mpoly_get_term_coeff_fmpz(tmp,c.at(order[0].second).p,0,CTX);int sign=fmpz_sgn(tmp)<0?-1:1;signs[j]=sign;uint64_t h=1469598103934665603ULL,terms=0;mix(h,order.size());
  for(auto [rk,r]:order){Pol&a=c.at(r);slong n=fmpz_mpoly_length(a.p,CTX);terms+=n;mix(h,rk);mix(h,n);
   for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);ulong coefficient=fmpz_fdiv_ui(tmp,prime);if(sign<0&&coefficient)coefficient=prime-coefficient;mix(h,e[0]);mix(h,e[1]);mix(h,e[2]);mix(h,coefficient);}
  }
  totalterms+=terms;bool found=false;
  for(auto rep:buckets[h]){Col&b=*cols[rep];bool equal=c.size()==b.size();Pol negative;
   if(equal)for(auto&[r,a]:c){auto it=b.find(r);if(it==b.end()){equal=false;break;}if(sign==signs[rep]){if(!fmpz_mpoly_equal(a.p,it->second.p,CTX)){equal=false;break;}}else{fmpz_mpoly_neg(negative.p,it->second.p,CTX);if(!fmpz_mpoly_equal(a.p,negative.p,CTX)){equal=false;break;}}}
   if(equal){duplicates.emplace_back(keys[j],keys[rep],sign*signs[rep]);operations<<"DUPLICATE\t"<<keys[j]<<"\t"<<keys[rep]<<"\t"<<sign*signs[rep]<<"\n";droppedterms+=terms;found=true;break;}rejections++;
  }
  if(!found){buckets[h].push_back(j);distinct++;}else{for(auto&[r,a]:c)rows[r].erase(j);cols[j].reset();}
 }
 exact_duplicate_count+=duplicates.size();std::cout<<"EXACT_DUPLICATE_SOURCE_REMOVAL "<<duplicates.size()<<" total "<<exact_duplicate_count<<" seconds "<<seconds()<<std::endl;
 };deduplicate_columns();

 std::cout<<"SOURCE_ONLY_ROW_COLUMN_CONTENTS_READY_FULL32_OUTPUT "<<rownorms<<" "<<colnorms<<" seconds "<<seconds()<<std::endl;
 auto termcount=[&](){uint64_t n=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)n+=fmpz_mpoly_length(a.p,CTX);return n;};uint64_t initialterms=termcount();std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string reason="NO_NONZERO_SOURCE_PIVOT";
 while(seconds()<budget){
  bool found=false;std::tuple<uint64_t,uint64_t,uint32_t,uint64_t>best;uint32_t pc=0,pr=0;
  std::vector<uint64_t> rowterms(rows.size(),0);for(auto&c:cols)if(c)for(auto&[r,a]:*c)rowterms[r]+=fmpz_mpoly_length(a.p,CTX);
  for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){
   uint64_t ct=0;for(auto&[r,a]:*cols[j])ct+=fmpz_mpoly_length(a.p,CTX);
   for(auto&[r,a]:*cols[j])if(nz(a)){uint64_t cost=(rows[r].size()-1)*(cols[j]->size()-1);uint64_t weighted=(rowterms[r]-1)*(ct-1)*fmpz_mpoly_length(a.p,CTX);auto score=std::make_tuple(weighted,cost,keys[j],vkeys[r]);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  }
  if(!found)break;Col&pivot=*cols[pc];Pol p=pivot.at(pr);logpoly("PIVOT",vkeys[pr],p);operations<<"SOURCE\t"<<keys[pc]<<"\n";std::vector<uint32_t>affected(rows[pr].begin(),rows[pr].end());std::sort(affected.begin(),affected.end());
  std::vector<std::unique_ptr<Pol>> pending_factors(ns);
  #pragma omp parallel for schedule(dynamic,1) num_threads(3)
  for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),g=gcdp(p,a),p1=divexact(p,g),a1=divexact(a,g);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b))c.emplace(r,std::move(b));}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second))c.erase(it);}}
   if(c.count(pr))throw std::runtime_error("source pivot row survived");
  }
  // A common factor is only a proposal. Every entry must divide exactly.
  uint32_t reference=ns;uint64_t cheapest=0;
  for(auto j:affected)if(j!=pc&&!cols[j]->empty()){uint64_t count=0;for(auto&[r,a]:*cols[j])count+=fmpz_mpoly_length(a.p,CTX);if(count>cheapest){cheapest=count;reference=j;}}
  Pol shared;fmpz_mpoly_one(shared.p,CTX);
  if(reference!=ns){Pol h=column_content(*cols[reference]);fmpz_mpoly_primitive_part(shared.p,h.p,CTX);if(!one(h)){for(auto&[r,a]:*cols[reference])a=divexact(a,h);pending_factors[reference]=std::make_unique<Pol>(std::move(h));}}
  uint32_t shared_successes=0;
  #pragma omp parallel for schedule(dynamic,1) num_threads(3) reduction(+:shared_successes)
  for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc||j==reference||cols[j]->empty())continue;Col&c=*cols[j];Pol total;fmpz_mpoly_one(total.p,CTX);
   if(!one(shared)){Col quotient;bool divides=true;for(auto&[r,a]:c){Pol q;if(!fmpz_mpoly_divides(q.p,a.p,shared.p,CTX)){divides=false;break;}quotient.emplace(r,std::move(q));}if(divides){c.swap(quotient);total=shared;shared_successes++;}}
   Pol h=column_content(c);if(!one(h)){for(auto&[r,a]:c)a=divexact(a,h);total=mul(total,h);}if(!one(total))pending_factors[j]=std::make_unique<Pol>(std::move(total));
  }
  std::cout<<"EXACT_SHARED_COLUMN_FACTOR_REUSE "<<shared_successes<<" seconds "<<seconds()<<std::endl;
  for(uint32_t j=0;j<ns;j++)if(pending_factors[j]){logpoly("COL",keys[j],*pending_factors[j]);colnorms++;}
  for(auto&rr:rows)rr.clear();for(uint32_t j=0;j<ns;j++)if(cols[j])for(auto&[r,a]:*cols[j])rows[r].insert(j);
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],vkeys[pr]);cols[pc].reset();if(pivots.size()%1==0){normalize_all_rows();deduplicate_columns();std::cout<<"PERIODIC_EXACT_ROW_CONTENT_REFRESH "<<pivots.size()<<" seconds "<<seconds()<<std::endl;}uint32_t active=0;for(auto&c:cols)if(c&&!c->empty())active++;uint64_t terms=termcount();std::cout<<"EXACT_GENERIC_SOURCE_RANK_PIVOT "<<pivots.size()<<" active "<<active<<" terms "<<terms<<" cost "<<std::get<0>(best)<<" seconds "<<seconds()<<std::endl;
  if(!active){reason="ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK";break;}
  if(argc>4&&pivots.size()>=(size_t)std::stoul(argv[4])){reason="FIXED_PIVOT_COUNT_CHECKPOINT";break;}
  if(terms>8000000ULL){reason="TERM_GROWTH_LIMIT_INCONCLUSIVE";break;}
  if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";
 }
 if(seconds()>=budget&&reason!="ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK")reason="TIME_BUDGET_INCONCLUSIVE";
 operations.close();uint32_t active=0;for(auto&c:cols)if(c&&!c->empty())active++;
 std::ofstream seq(std::string(argv[2])+"_pivots.txt");for(auto [key,row]:pivots)seq<<key<<" "<<row<<"\n";seq.close();
 bool saved=false;uint64_t bytes=0;std::string statepath=std::string(argv[2])+"_state.bin.gz";
 if(active){gzFile state=gzopen(statepath.c_str(),"wb1");if(!state)throw std::runtime_error("cannot open compressed state");auto raw=[&](const char*p,size_t n){bytes+=n;if(bytes>6000000000ULL||gzoffset(state)>800000000)throw std::runtime_error("compressed state resource budget exceeded; partial output only");if(gzwrite(state,p,n)!=(int)n)throw std::runtime_error("compressed state write failed");};auto w32=[&](uint32_t v){raw((char*)&v,4);};auto w64=[&](uint64_t v){raw((char*)&v,8);};w32(0x41533458);w32(0);w32(active);w32(0);
  for(uint32_t j=0;j<cols.size();j++)if(cols[j]&&!cols[j]->empty()){w32(keys[j]);w32(cols[j]->size());for(auto&[r,a]:*cols[j]){w64(vkeys[r]);slong n=fmpz_mpoly_length(a.p,CTX);w32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[0]>UINT32_MAX||e[1]>UINT32_MAX||e[2]>UINT32_MAX)throw std::runtime_error("full32 source exponent overflow");w32(e[0]);w32(e[1]);w32(e[2]);fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());raw(coeff.data(),coeff.size());}}}if(gzclose(state)!=Z_OK)throw std::runtime_error("compressed state close failed");saved=true;
 }
 std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\"status\":\""<<reason<<"\",\"initial_sources\":"<<ns<<",\"new_exact_generic_pivots\":"<<pivots.size()<<",\"nonzero_residual_source_columns\":"<<active<<",\"source_rows_normalized\":"<<rownorms<<",\"source_column_normalizations\":"<<colnorms<<",\"initial_terms\":"<<initialterms<<",\"remaining_terms\":"<<termcount()<<",\"state_saved\":"<<(saved?"true":"false")<<",\"state_bytes\":"<<bytes<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<reason<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
