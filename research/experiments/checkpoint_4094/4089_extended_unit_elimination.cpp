#include <flint/fmpq_poly.h>
#include <flint/fmpq.h>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <memory>
#include <algorithm>
#include <tuple>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>
using U=unsigned;
struct P{fmpq_poly_t p;P(){fmpq_poly_init(p);}P(const P&a){fmpq_poly_init(p);fmpq_poly_set(p,a.p);}P(P&&a)noexcept{fmpq_poly_init(p);fmpq_poly_swap(p,a.p);}~P(){fmpq_poly_clear(p);}P&operator=(const P&a){fmpq_poly_set(p,a.p);return *this;}P&operator=(P&&a)noexcept{fmpq_poly_swap(p,a.p);return *this;}};
using Col=std::unordered_map<U,P>;
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short input");return x;}
bool nz(const P&a){return!fmpq_poly_is_zero(a.p);}bool one(const P&a){return fmpq_poly_is_one(a.p);}P mul(const P&a,const P&b){P c;fmpq_poly_mul(c.p,a.p,b.p);return c;}P neg(const P&a){P c;fmpq_poly_neg(c.p,a.p);return c;}P exactdiv(const P&a,const P&b){P q,r;fmpq_poly_divrem(q.p,r.p,a.p,b.p);if(nz(r))throw std::runtime_error("nonexact polynomial division");return q;}
void addentry(Col&v,U r,const P&a){if(!nz(a))return;auto i=v.find(r);if(i==v.end())v.emplace(r,a);else{fmpq_poly_add(i->second.p,i->second.p,a.p);if(!nz(i->second))v.erase(i);}}
Col combine(const P&a,const Col&A,const P&b,const Col&B){Col v;if(nz(a))for(auto&[r,c]:A)addentry(v,r,mul(a,c));if(nz(b))for(auto&[r,c]:B)addentry(v,r,mul(b,c));return v;}
void subtract(Col&v,const P&a,const Col&Piv){if(!nz(a))return;for(auto&[r,c]:Piv)addentry(v,r,neg(mul(a,c)));}
void scale(Col&v,const P&a){if(one(a))return;for(auto&[r,c]:v)c=mul(a,c);}
U lead(const Col&v,const std::vector<U>&priority){auto i=std::min_element(v.begin(),v.end(),[&](auto&a,auto&b){return priority[a.first]<priority[b.first];});return i->first;}
void monic(Col&v,U r){if(v.empty())return;fmpq_t q;fmpq_init(q);auto&p=v.at(r);fmpq_poly_get_coeff_fmpq(q,p.p,fmpq_poly_degree(p.p));for(auto&[i,c]:v)fmpq_poly_scalar_div_fmpq(c.p,c.p,q);fmpq_clear(q);}
void save(const std::string&path,const std::vector<std::unique_ptr<Col>>&cols,U ns,U nt,U nr,const std::vector<U>&keys,const std::vector<uint64_t>&rowkeys){std::ofstream f(path,std::ios::binary);auto w32=[&](uint32_t x){f.write((char*)&x,4);};auto w64=[&](uint64_t x){f.write((char*)&x,8);};U active=0;for(U j=0;j<ns;j++)if(cols[j])active++;w32(0x41533552);w32(active);w32(nt);w32(nr);for(U j=0;j<cols.size();j++)if(cols[j])w32(keys[j]);for(auto r:rowkeys)w64(r);for(auto&ptr:cols)if(ptr){w32(ptr->size());for(auto&[r,c]:*ptr){w32(r);char*s=fmpq_poly_get_str(c.p);std::string q(s);flint_free(s);w32(q.size());f.write(q.data(),q.size());}}if(!f)throw std::runtime_error("state write failed");}

bool synthesize(std::vector<std::unique_ptr<Col>>&cols,U ns,U nr,std::vector<std::unordered_set<U>>&graph,std::ofstream&journal,const std::vector<U>&keys,const std::vector<uint64_t>&rowkeys){
 std::vector<U>rows;for(U r=0;r<nr;r++){bool has=false;for(U j:graph[r])if(j<ns){has=true;break;}if(has)rows.push_back(r);}
 std::sort(rows.begin(),rows.end(),[&](U a,U b){return std::make_pair(graph[a].size(),a)<std::make_pair(graph[b].size(),b);});
 for(U r:rows){std::vector<U>ids;for(U j:graph[r])if(j<ns&&cols[j]&&cols[j]->count(r))ids.push_back(j);if(ids.empty())continue;
 std::sort(ids.begin(),ids.end(),[&](U a,U b){return std::make_tuple(fmpq_poly_degree(cols[a]->at(r).p),cols[a]->size(),a)<std::make_tuple(fmpq_poly_degree(cols[b]->at(r).p),cols[b]->size(),b);});U pc=ids[0];P g=cols[pc]->at(r);std::vector<U>steps;
 for(U j:ids){if(j==pc)continue;P d;fmpq_poly_gcd(d.p,g.p,cols[j]->at(r).p);if(fmpq_poly_degree(d.p)<fmpq_poly_degree(g.p)){steps.push_back(j);g=std::move(d);if(fmpq_poly_degree(g.p)==0)break;}}
 if(fmpq_poly_degree(g.p)!=0)continue;
 for(U j:steps){Col&A=*cols[pc];Col&B=*cols[j];P av=A.at(r),bv=B.at(r),d,ss,tt;fmpq_poly_xgcd(d.p,ss.p,tt.p,av.p,bv.p);P test=mul(ss,av),more=mul(tt,bv);fmpq_poly_add(test.p,test.p,more.p);if(!fmpq_poly_equal(test.p,d.p))throw std::runtime_error("unit synthesis Bezout");P bd=exactdiv(bv,d),ad=neg(exactdiv(av,d));Col newA=combine(ss,A,tt,B),newB=combine(bd,A,ad,B);if(newB.count(r)||!fmpq_poly_equal(newA.at(r).p,d.p))throw std::runtime_error("unit synthesis unimodularity");for(auto&[rr,c]:A)graph[rr].erase(pc);for(auto&[rr,c]:B)graph[rr].erase(j);A=std::move(newA);B=std::move(newB);for(auto&[rr,c]:A)graph[rr].insert(pc);for(auto&[rr,c]:B)graph[rr].insert(j);journal<<"GCD "<<keys[pc]<<" "<<keys[j]<<" "<<rowkeys[r]<<"\n";}
 if(fmpq_poly_degree(cols[pc]->at(r).p)!=0)throw std::runtime_error("failed unit synthesis");std::cout<<"EXACT_BEZOUT_UNIT_SYNTHESIZED steps="<<steps.size()<<" source="<<keys[pc]<<" row="<<rowkeys[r]<<std::endl;return true;
 }
 return false;
}
int main(int argc,char**argv){try{if(argc<4)return 2;auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);std::string prefix=argv[2];std::ifstream f(argv[1],std::ios::binary);auto magic=r32(f);if(magic!=0x41533548&&magic!=0x41533552)throw std::runtime_error("magic");U ns=r32(f),nt=r32(f),nr=r32(f);std::vector<U>keys;for(U i=0;i<ns+nt;i++)keys.push_back(r32(f));std::vector<uint64_t>rowkeys;for(U i=0;i<nr;i++)rowkeys.push_back(r64(f));std::vector<std::unique_ptr<Col>>cols;std::vector<std::unordered_set<U>>graph(nr);for(U j=0;j<ns+nt;j++){auto col=std::make_unique<Col>();U nn=r32(f);for(U k=0;k<nn;k++){U r=r32(f),nc=r32(f);P a;if(magic==0x41533548){for(U h=0;h<nc;h++){int64_t c;f.read((char*)&c,8);fmpq_poly_set_coeff_si(a.p,h,c);}}else{std::string ss(nc,0);f.read(ss.data(),nc);if(fmpq_poly_set_str(a.p,ss.c_str()))throw std::runtime_error("bad rational polynomial");}if(nz(a)){col->emplace(r,std::move(a));graph[r].insert(j);}}cols.push_back(std::move(col));}std::cout<<"EXACT_QQ_T_MODULE_LOADED "<<ns<<" rows="<<nr<<" targets="<<nt<<" seconds="<<sec()<<std::endl;std::ofstream journal(prefix+"_unit_pivots.txt");U units=0;bool timed=false;
while(true){if(sec()>budget){timed=true;break;}bool found=false;U pc=0,pr=0;std::tuple<uint64_t,U,U>best;for(U j=0;j<ns;j++)if(cols[j])for(auto&[r,a]:*cols[j])if(fmpq_poly_degree(a.p)==0){uint64_t cost=uint64_t(cols[j]->size()-1)*(graph[r].size()-1);auto score=std::make_tuple(cost,j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}if(!found){if(synthesize(cols,ns,nr,graph,journal,keys,rowkeys))continue;break;}Col&Piv=*cols[pc];fmpq_t c;fmpq_init(c);fmpq_poly_get_coeff_fmpq(c,Piv.at(pr).p,0);for(auto&[r,a]:Piv)fmpq_poly_scalar_div_fmpq(a.p,a.p,c);fmpq_clear(c);if(!one(Piv.at(pr)))throw std::runtime_error("unit normalization");auto affected=std::vector<U>(graph[pr].begin(),graph[pr].end());for(U j:affected){if(j==pc)continue;Col&v=*cols[j];P a=v.at(pr);for(auto&[r,b]:Piv){auto old=v.find(r);P product=mul(a,b);if(old==v.end()){fmpq_poly_neg(product.p,product.p);if(nz(product)){v.emplace(r,std::move(product));graph[r].insert(j);}}else{fmpq_poly_sub(old->second.p,old->second.p,product.p);if(!nz(old->second)){v.erase(old);graph[r].erase(j);}}}if(v.count(pr))throw std::runtime_error("unit row survived");}journal<<keys[pc]<<" "<<rowkeys[pr]<<"\n";for(auto&[r,a]:Piv)graph[r].erase(pc);cols[pc].reset();units++;if(units%25==0)std::cout<<"EXACT_CONSTANT_UNIT_PIVOTS "<<units<<" seconds="<<sec()<<std::endl;bool all=true;for(U j=ns;j<ns+nt;j++)if(!cols[j]->empty())all=false;if(all)break;}
save(prefix+"_unit_state.bin",cols,ns,nt,nr,keys,rowkeys);std::cout<<"EXACT_UNIT_PREFIX_SAVED "<<units<<" seconds="<<sec()<<std::endl;if(timed){std::cout<<"TIME_BUDGET_UNIT_PREFIX_ONLY"<<std::endl;return 0;}

U remaining=0;for(U j=ns;j<ns+nt;j++)if(!cols[j]->empty())remaining++;
std::ofstream result(prefix+"_annihilators.txt");if(!remaining){for(U j=ns;j<ns+nt;j++)result<<keys[j]<<" 1  1\n";std::cout<<"PASS_EXACT_GLOBAL_QQ_T_ALL_TARGETS_MEMBER_WITH_NO_PARAMETER_INVERSION seconds="<<sec()<<std::endl;}else std::cout<<"EXACT_EXTENDED_UNIT_PREFIX_ONLY remaining_targets="<<remaining<<" seconds="<<sec()<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
