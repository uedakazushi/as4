// Constant-field reversal of a completed prescribed source prefix.
// No linear system larger than the external292 residual system is solved.
// Reverse the actual positive scalar SLP and lift a residual left functional.
// 828 prescribed pivots,1665 original sources,1365 rows,120s,2GiB.
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <unistd.h>
#include <sys/resource.h>
static void need(bool b,const char*s){if(!b)throw std::runtime_error(s);}
struct Z{
 fmpz_t v;Z(){fmpz_init(v);}Z(const Z&o){fmpz_init_set(v,o.v);}Z(Z&&o)noexcept{fmpz_init(v);fmpz_swap(v,o.v);}~Z(){fmpz_clear(v);}
 Z&operator=(const Z&o){fmpz_set(v,o.v);return *this;}Z&operator=(Z&&o)noexcept{fmpz_swap(v,o.v);return *this;}
};
struct Q{
 fmpq_t v;Q(){fmpq_init(v);}Q(const Q&o){fmpq_init(v);fmpq_set(v,o.v);}Q(Q&&o)noexcept{fmpq_init(v);fmpq_swap(v,o.v);}~Q(){fmpq_clear(v);}
 Q&operator=(const Q&o){fmpq_set(v,o.v);return *this;}Q&operator=(Q&&o)noexcept{fmpq_swap(v,o.v);return *this;}
};
using Col=std::unordered_map<uint64_t,Z>;
static uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);need(bool(f),"short32");return x;}
static uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);need(bool(f),"short64");return x;}
static Q rational(const std::string&s){Q q;need(fmpq_set_str(q.v,s.c_str(),10)==0,"bad rational");fmpq_canonicalise(q.v);return q;}
static std::string text(const Q&q){char*s=fmpq_get_str(nullptr,10,q.v);std::string v(s);flint_free(s);return v;}
static Z primitive(Col&c){Z h;for(auto&[r,a]:c)fmpz_gcd(h.v,h.v,a.v);if(fmpz_is_zero(h.v))fmpz_one(h.v);for(auto&[r,a]:c)fmpz_divexact(a.v,a.v,h.v);return h;}
struct Step{size_t target,pivot;Z p1,a1,h;};
struct Pivot{uint64_t row;Col col;};
int main(int argc,char**argv){try{
 need(argc==6,"input,prefix,weights,lambda,outdir required");alarm(130);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory limit");
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream seq(argv[2]);size_t dummy,np;seq>>dummy>>np;need(np==828,"828 gate");std::vector<std::pair<uint32_t,uint64_t>>sequence(np);std::unordered_set<uint32_t>wanted;
 for(auto&[key,row]:sequence){seq>>key>>row;need(bool(seq),"short prefix");wanted.insert(key);}
 std::ifstream wf(argv[3]);size_t n;wf>>n;need(n==292,"292 residual gate");std::vector<uint32_t>reskeys(n);std::vector<std::vector<Q>>weights(n,std::vector<Q>(2));
 for(size_t i=0;i<n;++i){std::string a,b;wf>>reskeys[i]>>a>>b;need(bool(wf),"short weights");wanted.insert(reskeys[i]);weights[i][0]=rational(a);weights[i][1]=rational(b);}
 need(wanted.size()==1120,"1120 independent original columns");wanted.insert(1665);wanted.insert(1667);
 std::ifstream in(argv[1],std::ios::binary);need(r32(in)==0x4153344B&&r32(in)==0,"input magic");size_t ns=r32(in),nt=r32(in);need(ns==1665&&nt==3,"original dimensions");
 std::vector<Col>cols;std::vector<uint32_t>keys;std::unordered_map<uint32_t,size_t>index;std::vector<Z>initial;
 std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;
 for(size_t j=0;j<ns+nt;++j){uint32_t key=r32(in);size_t nz=r32(in);Col col;
  for(size_t i=0;i<nz;++i){uint64_t row=r64(in);need(r32(in)==1&&r32(in)==0,"constant field only");size_t len=r32(in);need(len<20000,"integer text gate");std::string s(len,0);in.read(s.data(),len);need(bool(in),"short integer");
   if(wanted.count(key)){Z a;need(fmpz_set_str(a.v,s.c_str(),10)==0&&fmpz_bits(a.v)<=40000,"input integer gate");col.emplace(row,std::move(a));}}
  if(wanted.count(key)){size_t at=cols.size();index[key]=at;keys.push_back(key);initial.push_back(primitive(col));for(auto&[r,a]:col)rows[r].insert(at);cols.push_back(std::move(col));}}
 need(cols.size()==1122&&rows.size()<=1365,"selected dimensions");std::vector<Step>steps;steps.reserve(800000);std::vector<Pivot>pivots;pivots.reserve(np);
 for(size_t h=0;h<np;++h){need(seconds()<120,"120-second reverse-prefix cap");auto[key,pr]=sequence[h];size_t pc=index.at(key);Col&pivot=cols[pc];need(pivot.count(pr),"prescribed pivot absent");Z p=pivot.at(pr);need(!fmpz_is_zero(p.v),"zero pivot");auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(size_t j:affected){if(j==pc)continue;Col&c=cols[j];Z g,p1,a1;fmpz_gcd(g.v,p.v,c.at(pr).v);fmpz_divexact(p1.v,p.v,g.v);fmpz_divexact(a1.v,c.at(pr).v,g.v);
   if(!fmpz_is_one(p1.v))for(auto&[r,v]:c)fmpz_mul(v.v,v.v,p1.v);
   for(auto&[r,v]:pivot){Z b;fmpz_mul(b.v,a1.v,v.v);auto it=c.find(r);if(it==c.end()){fmpz_neg(b.v,b.v);if(!fmpz_is_zero(b.v)){c.emplace(r,std::move(b));rows[r].insert(j);}}
    else{fmpz_sub(it->second.v,it->second.v,b.v);if(fmpz_is_zero(it->second.v)){c.erase(it);rows[r].erase(j);}}}
   need(!c.count(pr),"pivot survived");Z content=primitive(c);steps.push_back({j,pc,std::move(p1),std::move(a1),std::move(content)});need(steps.size()<=1000000,"SLP million gate");}
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.push_back({pr,std::move(pivot)});
  if((h+1)%100==0)std::cout<<"EXACT_CONSTANT_PREFIX "<<h+1<<" steps "<<steps.size()<<" seconds "<<seconds()<<std::endl;
 }
 // Recheck the proposed residual identities against this independent prefix.
 std::vector<uint32_t>targetkeys={1665,1667};
 for(size_t l=0;l<2;++l){std::unordered_map<uint64_t,Q>sum;for(auto&[r,a]:cols[index.at(targetkeys[l])])fmpq_set_fmpz(sum[r].v,a.v);
  for(size_t j=0;j<n;++j)for(auto&[r,a]:cols[index.at(reskeys[j])]){Q v;fmpq_mul_fmpz(v.v,weights[j][l].v,a.v);fmpq_sub(sum[r].v,sum[r].v,v.v);}
  for(auto&[r,a]:sum)need(fmpq_is_zero(a.v),"residual proposed weight fails actual prefix");}
 std::vector<std::vector<Q>>adj(2,std::vector<Q>(cols.size()));
 for(size_t l=0;l<2;++l){fmpq_one(adj[l][index.at(targetkeys[l])].v);for(size_t j=0;j<n;++j)fmpq_neg(adj[l][index.at(reskeys[j])].v,weights[j][l].v);}
 for(auto it=steps.rbegin();it!=steps.rend();++it){for(size_t l=0;l<2;++l){Q&v=adj[l][it->target];if(fmpq_is_zero(v.v))continue;Q divided,contribution;fmpq_div_fmpz(divided.v,v.v,it->h.v);fmpq_mul_fmpz(contribution.v,divided.v,it->a1.v);fmpq_sub(adj[l][it->pivot].v,adj[l][it->pivot].v,contribution.v);fmpq_mul_fmpz(v.v,divided.v,it->p1.v);need(fmpz_bits(fmpq_numref(v.v))<=40000&&fmpz_bits(fmpq_denref(v.v))<=40000,"reverse rational40000bit gate");}}
 std::string folder=argv[5];std::ofstream output(folder+"/original_weights.tsv");
 for(size_t j=0;j<keys.size();++j)if(keys[j]<1665){output<<keys[j];for(size_t l=0;l<2;++l){Q v,den;fmpq_div_fmpz(v.v,adj[l][j].v,initial[j].v);size_t ti=index.at(targetkeys[l]);fmpq_div_fmpz(den.v,adj[l][ti].v,initial[ti].v);need(!fmpq_is_zero(den.v),"target scaling vanished");fmpq_div(v.v,v.v,den.v);fmpq_neg(v.v,v.v);output<<'\t'<<text(v);}output<<'\n';}output.close();need(bool(output),"weights output");
 std::ifstream lf(argv[4]);size_t nl;lf>>nl;std::unordered_map<uint64_t,Q>lambda;
 for(size_t i=0;i<nl;++i){uint64_t r;std::string c;lf>>r>>c;need(bool(lf),"short lambda");lambda[r]=rational(c);}
 for(auto it=pivots.rbegin();it!=pivots.rend();++it){Q dot;for(auto&[r,a]:it->col){auto q=lambda.find(r);if(q!=lambda.end()){Q term;fmpq_mul_fmpz(term.v,q->second.v,a.v);fmpq_add(dot.v,dot.v,term.v);}}
  fmpq_div_fmpz(dot.v,dot.v,it->col.at(it->row).v);fmpq_sub(lambda[it->row].v,lambda[it->row].v,dot.v);}
 std::ofstream lo(folder+"/original_lambda.tsv");size_t nonzero=0;for(auto&[r,a]:lambda)if(!fmpq_is_zero(a.v)){lo<<r<<'\t'<<text(a)<<'\n';nonzero++;}lo.close();need(bool(lo),"lambda output");
 need(seconds()<120,"120-second whole gate");std::ofstream meta(folder+"/reverse_status.json");meta<<"{\"status\":\"EXACT_CONSTANT_PREFIX_REVERSE_SLP_ORIGINAL_WEIGHTS_AND_LEFT_FUNCTIONAL\",\"pivots\":828,\"SLP_steps\":"<<steps.size()<<",\"selected_sources\":1120,\"lambda_nonzeros\":"<<nonzero<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<"PASS_PREFIX_REVERSE_ORIGINAL_WEIGHTS_AND_LAMBDA "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
