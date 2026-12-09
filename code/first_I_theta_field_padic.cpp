#ifndef AS4_THETA_SIGNED128
#define AS4_BIG_RESIDUAL
#endif
#ifdef AS4_THETA_FIXED256
#undef AS4_BIG_RESIDUAL
#endif
#define AS4_PARALLEL_RESIDUAL
// Two-component integer Dixon in QQ[k,theta]/(g,ell0+ell1*theta).
// ell1 is invertible modulo g; residuals retain INTEGER slack in both relations.
// degree64/time600/digits4096/nnz1m gates are retained. The default backend
// retains the unrolled component gates. AS4_EXTENSION_MATRICES instead
// constructs n-square extension matrices with a separate aggregate
// 25-million-coefficient storage gate, and never forms unrolled matrices.
// The residual keeps polynomial slack multiples of the ORIGINAL nonmonic g.
// Only an exact all495-row replay produces a success file.
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <future>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <vector>
#ifdef AS4_SHARED_DENOMINATOR
#include "first_I_shared_denominator.hpp"
#endif
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
#include "first_I_grouped_reconstruction.hpp"
#endif
#ifdef AS4_THETA_FIXED256
#include <boost/multiprecision/cpp_int.hpp>
using I=boost::multiprecision::int256_t;using UI=boost::multiprecision::uint256_t;
#ifdef AS4_THETA_RESIDUAL192
static constexpr unsigned COEFFICIENT_BITS=230,RESIDUAL_BITS=188;
#else
static constexpr unsigned COEFFICIENT_BITS=230,RESIDUAL_BITS=252;
#endif
#elif defined(AS4_BIG_RESIDUAL)
#include <gmpxx.h>
using I=mpz_class;using UI=I;
static constexpr unsigned COEFFICIENT_BITS=4096,RESIDUAL_BITS=4096;
#else
using I=__int128_t;using UI=__uint128_t;
static constexpr unsigned COEFFICIENT_BITS=110,RESIDUAL_BITS=124;
#endif
using U=uint64_t;
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
static U mod(const I&a,U p){I r=a%p;
#ifdef AS4_BIG_RESIDUAL
 if(r<0)r+=p;return r.get_ui();
#else
 return r<0?U(r+p):U(r);
#endif
}
static UI magnitude(const I&a){if(a<0)return UI(-a);return UI(a);}
static void l1_add(UI&bound,const I&v){
#ifdef AS4_THETA_FIXED256
 require(magnitude(v)<(UI(1)<<226)&&bound<(UI(1)<<226),"fixed256 L1 accumulation gate");
#endif
 bound+=magnitude(v);
#ifdef AS4_THETA_FIXED256
 require(bound<(UI(1)<<226),"fixed256 L1 accumulation gate");
#endif
}
static U powmod(U a,U b,U p){U v=1;for(;b;b>>=1,a=a*a%p)if(b&1)v=v*a%p;return v;}
#ifdef AS4_THETA_RESIDUAL192
#include "first_I_residual192.hpp"
using R=Residual192;static U theta_two192=0;
static U mod(const R&r,U p){return r.modulo(p,theta_two192);}
#else
using R=I;
#endif
static I integer(const std::string&s){
#ifdef AS4_BIG_RESIDUAL
 require(!s.empty(),"empty integer");I v(s);require(magnitude(v)<(I(1)<<COEFFICIENT_BITS),"multiprecision coefficient4096bit gate");return v;
#else
 bool neg=s[0]=='-';UI v=0;for(size_t i=neg;i<s.size();++i){require(s[i]>='0'&&s[i]<='9',"bad integer text");v=v*10+s[i]-'0';require(v<(UI(1)<<COEFFICIENT_BITS),"coefficient110bit gate");}return neg?-I(v):I(v);
#endif
}
struct Entry{size_t r,c,a,t;I value;U residue;std::string text;
#ifdef AS4_THETA_SPLIT_ACCUM128
 int64_t small64;
#endif
#ifdef AS4_THETA_RESIDUAL192
 Coefficient192 fast=Coefficient192(I(0));
#endif
};
struct Step{size_t swap;U inverse;std::vector<U> lower,upper;};
#ifdef AS4_EXTENSION_MATRICES
#ifdef AS4_FQ_EVALUATION
#include "first_I_fq_evaluation_component.hpp"
#else
#include "first_I_fq_component.hpp"
#endif
#else
struct Component{
 size_t degree,size,front,core;U p;std::vector<U> h;std::vector<std::vector<std::vector<U>>> powers;std::vector<Step> steps;nmod_mat_t inverse;
 Component(size_t e,size_t n,U prime,std::vector<U> poly,size_t md,size_t cap,const std::vector<U>&ell0,const std::vector<U>&ell1):degree(e),size(e*n),p(prime),h(std::move(poly)){
  require(size<=6000,"full modular component6000 gate");front=size>cap?size-cap:0;core=size-front;require(front<=1000&&core<=5000,"modular front/core gate");
  powers.assign(2,std::vector<std::vector<U>>(md+1,std::vector<U>(degree)));powers[0][0][0]=1;
  nmod_poly_t H,L0,L1,T;nmod_poly_init(H,p);nmod_poly_init(L0,p);nmod_poly_init(L1,p);nmod_poly_init(T,p);
  for(size_t j=0;j<h.size();++j)nmod_poly_set_coeff_ui(H,j,h[j]);
  for(size_t j=0;j<ell0.size();++j)nmod_poly_set_coeff_ui(L0,j,ell0[j]);
  for(size_t j=0;j<ell1.size();++j)nmod_poly_set_coeff_ui(L1,j,ell1[j]);
  nmod_poly_rem(L0,L0,H);nmod_poly_rem(L1,L1,H);require(nmod_poly_invmod(T,L1,H),"ell1 not invertible modulo prime factor");nmod_poly_mulmod(T,T,L0,H);nmod_poly_neg(T,T);
  for(size_t j=0;j<degree;++j)powers[1][0][j]=nmod_poly_get_coeff_ui(T,j);
  nmod_poly_clear(H);nmod_poly_clear(L0);nmod_poly_clear(L1);nmod_poly_clear(T);
  for(size_t theta=0;theta<2;++theta)for(size_t t=1;t<=md;++t){U top=powers[theta][t-1][degree-1];for(size_t j=0;j<degree;++j)powers[theta][t][j]=((j?powers[theta][t-1][j-1]:0)+p-top*h[j]%p)%p;}
  nmod_mat_init(inverse,core,core,p);
 }
 ~Component(){nmod_mat_clear(inverse);}
 void build(const std::vector<Entry>& entries,const std::vector<int>&positions){
  nmod_mat_t A;nmod_mat_init(A,size,size,p);
  for(const auto&t:entries)if(positions[t.r]>=0){size_t r=positions[t.r];for(size_t b=0;b<degree;++b)for(size_t u=0;u<degree;++u){U &v=nmod_mat_entry(A,r*degree+u,t.c*degree+b);v=(v+t.residue*powers[t.t][t.a+b][u])%p;}}
  for(size_t i=0;i<front;++i){size_t hit=i;while(hit<size&&!nmod_mat_entry(A,hit,i))++hit;require(hit<size,"bad prime front pivot");
   if(hit!=i)for(size_t j=0;j<size;++j)std::swap(nmod_mat_entry(A,i,j),nmod_mat_entry(A,hit,j));
   Step s;s.swap=hit;s.inverse=powmod(nmod_mat_entry(A,i,i),p-2,p);s.upper.resize(size-i-1);s.lower.resize(size-i-1);
   for(size_t j=i+1;j<size;++j)s.upper[j-i-1]=nmod_mat_entry(A,i,j)*s.inverse%p;
   for(size_t r=i+1;r<size;++r){U a=nmod_mat_entry(A,r,i);s.lower[r-i-1]=a;if(a)for(size_t j=i+1;j<size;++j)if(s.upper[j-i-1])nmod_mat_entry(A,r,j)=(nmod_mat_entry(A,r,j)+p-a*s.upper[j-i-1]%p)%p;}
   steps.push_back(std::move(s));
  }
  nmod_mat_t C;nmod_mat_init(C,core,core,p);for(size_t i=0;i<core;++i)for(size_t j=0;j<core;++j)nmod_mat_entry(C,i,j)=nmod_mat_entry(A,front+i,front+j);nmod_mat_clear(A);
  int good=nmod_mat_inv(inverse,C);nmod_mat_clear(C);require(good,"bad prime: modular component singular");
 }
 std::vector<U> solve(const std::vector<U>&residual,size_t stride,const std::vector<size_t>&selected,size_t n)const{
  std::vector<U> rhs(size),x(size);
  for(size_t i=0;i<n;++i)for(size_t j=0;j<degree;++j){U sum=0;for(size_t theta=0;theta<2;++theta)for(size_t a=0;a<stride;++a)sum+=residual[(2*i+theta)*stride+a]*powers[theta][a][j];rhs[i*degree+j]=sum%p;}
  for(size_t i=0;i<front;++i){const auto&s=steps[i];std::swap(rhs[i],rhs[s.swap]);rhs[i]=rhs[i]*s.inverse%p;for(size_t h=i+1;h<size;++h)rhs[h]=(rhs[h]+p-s.lower[h-i-1]*rhs[i]%p)%p;}
  for(size_t i=0;i<core;++i){U sum=0;for(size_t j=0;j<core;++j)sum+=nmod_mat_entry(inverse,i,j)*rhs[front+j];x[front+i]=sum%p;}
  for(size_t back=front;back;--back){size_t i=back-1;U sum=0;for(size_t j=i+1;j<size;++j)sum+=steps[i].upper[j-i-1]*x[j];x[i]=(rhs[i]+p-sum%p)%p;}
  return x;
 }
};
#endif
int main(int argc,char**argv){try{
#ifdef AS4_FQ_AVX2
 require(__builtin_cpu_supports("avx2"),"AVX2 extension-matrix backend needs AVX2 CPU");
#endif
 require(argc==2,"usage: factored_field_padic INPUT_DIRECTORY");std::string dir=argv[1];auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 U p;size_t nr,n,d,md,corecap,cap,budget,nnz,nf;std::ifstream header(dir+"/header.txt");header>>p>>nr>>n>>d>>md>>corecap>>cap>>budget>>nnz>>nf;
 require(bool(header)&&p<(1UL<<24)&&p>3&&nr*2<=1000&&n<=500&&cap<=4096&&budget<=600&&corecap<=5000&&nnz<=1000000&&nf<=64,"finite input gate");
#ifdef AS4_AGGREGATE_FIELDS
#ifndef AS4_EXTENSION_MATRICES
#error Aggregate fields require the compressed extension-matrix algorithm.
#endif
 require(d<=128&&md<=256&&2*nr*(md+1)<=200000,"compressed aggregate field/residual-storage gate");
#else
 require(d<=64&&md<=160,"original field64/k-degree160 gate");
#endif
 size_t stride=md+1;
#ifdef AS4_THETA_RESIDUAL192
 theta_two192=powmod(2,192,p);
#endif
#ifdef AS4_EXTENSION_MATRICES
 require(n*n*d<=corecap*corecap,"aggregate compressed inverse-storage gate");
#endif
 std::remove((dir+"/coordinates.tsv").c_str());std::remove((dir+"/native_status.json").c_str());
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
 std::remove((dir+"/reconstruction_candidate.tsv").c_str());
#endif
 std::vector<size_t>selected(n);std::vector<int>positions(nr,-1);std::ifstream rr(dir+"/rows.txt");for(size_t i=0;i<n;++i){rr>>selected[i];require(selected[i]<nr&&positions[selected[i]]<0,"selected rows");positions[selected[i]]=i;}
 fmpz_poly_t G;fmpz_poly_init(G);std::vector<I>gi(d+1);std::vector<U>gp(d+1);std::ifstream gf(dir+"/g.txt");UI gl1=0;
 for(size_t a=0;a<=d;++a){std::string s;gf>>s;gi[a]=integer(s);gp[a]=mod(gi[a],p);l1_add(gl1,gi[a]);fmpz_t v;fmpz_init(v);fmpz_set_str(v,s.c_str(),10);fmpz_poly_set_coeff_fmpz(G,a,v);fmpz_clear(v);}require(gp[d],"bad leading prime");U ilc=powmod(gp[d],p-2,p);
 std::vector<Entry>entries;entries.reserve(nnz);std::vector<UI>rowbound(nr,0);std::ifstream ef(dir+"/source.txt");
 for(size_t j=0;j<nnz;++j){Entry e;ef>>e.r>>e.c>>e.a>>e.t>>e.text;require(bool(ef)&&e.r<nr&&e.c<n&&e.t<2&&e.a+d-1<=md,"source term");e.value=integer(e.text);e.residue=mod(e.value,p);l1_add(rowbound[e.r],e.value);
#ifdef AS4_THETA_SPLIT_ACCUM128
 require(magnitude(e.value)<(UI(1)<<63),"split-accumulation source coefficient63bit gate");e.small64=static_cast<int64_t>(e.value);
#endif
#ifdef AS4_THETA_RESIDUAL192
 e.fast=Coefficient192(e.value);
#endif
 entries.push_back(std::move(e));}
#ifdef AS4_THETA_SPLIT_ACCUM128
 require(*std::max_element(rowbound.begin(),rowbound.end())<(UI(1)<<100),"split-accumulation L1 source100bit gate");
#endif
 fmpz*coefs=_fmpz_vec_init(nnz);for(size_t j=0;j<nnz;++j)fmpz_set_str(coefs+j,entries[j].text.c_str(),10);
 std::vector<I>rhs(2*nr*stride);std::ifstream bf(dir+"/rhs.txt");fmpz*B=_fmpz_vec_init(2*nr*stride);UI bbound=0;
 for(size_t i=0;i<2*nr;++i){size_t len;bf>>len;require(len<=stride,"rhs degree");UI bound=0;for(size_t a=0;a<len;++a){std::string s;bf>>s;rhs[i*stride+a]=integer(s);l1_add(bound,rhs[i*stride+a]);fmpz_set_str(B+i*stride+a,s.c_str(),10);}bbound=std::max(bbound,bound);}
 std::vector<I>ell[2];std::vector<U>ellp[2];UI ellbound=0;fmpz_poly_t E0,E1;fmpz_poly_init(E0);fmpz_poly_init(E1);std::ifstream elf(dir+"/ell.txt");
 for(size_t t=0;t<2;++t){size_t len;elf>>len;require(len&&len+d-2<=md,"theta relation degree gate");ell[t].resize(len);ellp[t].resize(len);for(size_t a=0;a<len;++a){std::string value;elf>>value;ell[t][a]=integer(value);ellp[t][a]=mod(ell[t][a],p);l1_add(ellbound,ell[t][a]);fmpz_t v;fmpz_init(v);fmpz_set_str(v,value.c_str(),10);fmpz_poly_set_coeff_fmpz(t?E1:E0,a,v);fmpz_clear(v);}}
 nmod_poly_t GP,IP,LP;nmod_poly_init(GP,p);nmod_poly_init(IP,p);nmod_poly_init(LP,p);for(size_t a=0;a<gp.size();++a)nmod_poly_set_coeff_ui(GP,a,gp[a]);for(size_t a=0;a<ellp[1].size();++a)nmod_poly_set_coeff_ui(LP,a,ellp[1][a]);nmod_poly_rem(LP,LP,GP);require(nmod_poly_invmod(IP,LP,GP),"ell1 not invertible modulo whole g");nmod_poly_clear(LP);
 UI bound=bbound+2*p*(*std::max_element(rowbound.begin(),rowbound.end())+gl1+ellbound);require(bound<(UI(1)<<RESIDUAL_BITS),"integer residual bit-size gate");
#ifdef AS4_THETA_RESIDUAL192
 std::vector<Coefficient192>fg,fe[2];for(const auto&v:gi)fg.emplace_back(v);for(size_t t=0;t<2;++t)for(const auto&v:ell[t])fe[t].emplace_back(v);
#endif
 std::vector<std::unique_ptr<Component>> components;std::ifstream ff(dir+"/factors.txt");size_t sumdegrees=0;for(size_t i=0;i<nf;++i){size_t e;ff>>e;require(e>0&&e<=64,"factor degree");std::vector<U>h(e+1);for(auto&v:h){ff>>v;require(v<p,"factor coefficient");}require(h[e]==1,"monic factor");sumdegrees+=e;components.push_back(std::make_unique<Component>(e,n,p,std::move(h),md,corecap,ellp[0],ellp[1]));}require(sumdegrees==d,"factor sum");
 std::vector<std::vector<U>>crt(d,std::vector<U>(d));std::ifstream cf(dir+"/crt.txt");for(auto&row:crt)for(auto&v:row){cf>>v;require(v<p,"CRT coefficient");}
 std::mutex output;auto build=[&](size_t parity){for(size_t i=parity;i<nf;i+=2){components[i]->build(entries,positions);std::lock_guard<std::mutex>lock(output);std::cout<<"COMPONENT_INVERSE_READY degree "<<components[i]->degree<<" core "<<components[i]->core<<" seconds "<<seconds()<<std::endl;require(seconds()<budget,"inverse time gate");}};
 std::cout<<"FACTORED_INVERSES_BEGIN "<<nf<<" seconds "<<seconds()<<std::endl;auto future=std::async(std::launch::async,[&](){build(0);});build(1);future.get();
 std::vector<R>res(2*n*stride);for(size_t i=0;i<n;++i)for(size_t t=0;t<2;++t)for(size_t a=0;a<stride;++a)res[(2*i+t)*stride+a]=rhs[(2*selected[i]+t)*stride+a];
#ifdef AS4_PARALLEL_RESIDUAL
 // Rows have disjoint GMP destinations. Group once; no residual cell is
 // written by two workers, and digit/entry/G data are read-only.
 std::vector<std::vector<size_t>>rowentries(n);
 for(size_t z=0;z<entries.size();++z)if(positions[entries[z].r]>=0)rowentries[positions[entries[z].r]].push_back(z);
#endif
 fmpz*accum=_fmpz_vec_init(n*d);fmpz_t power;fmpz_init_set_ui(power,1);std::vector<fmpq>rat(n*d);for(auto&q:rat)fmpq_init(&q);bool passed=false;size_t digits=0;double field_cost=0,residual_cost=0;
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
 // Pack as many base-p digits as fit below2^63. At p~2^23 this is two.
 // Checkpoints always flush. The accumulated integer is unchanged.
 std::vector<U>pending(n*d);U pending_power=1;size_t pending_count=0,batch_length=1;U capacity=p;
 while(capacity<((U(1)<<63)-1)/p){capacity*=p;++batch_length;}
 fmpz_t batch_power;fmpz_init_set_ui(batch_power,1);
#endif
 std::vector<std::vector<size_t>>allrowentries(nr);for(size_t z=0;z<entries.size();++z)allrowentries[entries[z].r].push_back(z);
#ifdef AS4_SHARED_DENOMINATOR
 bool tried16=false;
#endif
 for(size_t iteration=1;iteration<=cap&&seconds()<budget;++iteration){
  double phase_start=seconds();
  std::vector<U>digit(n*d),field(n*d),resmod(res.size());size_t offset=0;
  // Each exact integer residue is reduced once, then reused by all field
  // factors and basis coordinates. This avoids degree(g)-fold repeated
  // fixed-width/GMP divisions without changing any arithmetic result.
  for(size_t j=0;j<res.size();++j)resmod[j]=mod(res[j],p);
  for(const auto&c:components){auto xx=c->solve(resmod,stride,selected,n);for(size_t j=0;j<n;++j)for(size_t a=0;a<c->degree;++a)field[j*d+offset+a]=xx[j*c->degree+a];offset+=c->degree;}
  for(size_t j=0;j<n;++j)for(size_t a=0;a<d;++a){U sum=0;for(size_t b=0;b<d;++b)sum+=field[j*d+b]*crt[b][a];digit[j*d+a]=sum%p;
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
   pending[j*d+a]+=pending_power*digit[j*d+a];
#else
   fmpz_addmul_ui(accum+j*d+a,power,digit[j*d+a]);
#endif
  }
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
  ++pending_count;pending_power*=p;bool flush=pending_count==batch_length||(iteration&(iteration-1))==0||iteration%256==0||iteration==cap;
  if(flush){for(size_t j=0;j<n*d;++j){fmpz_addmul_ui(accum+j,batch_power,pending[j]);pending[j]=0;}fmpz_mul_ui(batch_power,batch_power,pending_power);pending_count=0;pending_power=1;}
#endif
  field_cost+=seconds()-phase_start;phase_start=seconds();
  auto update_rows=[&](size_t phase){nmod_poly_t v,qq;nmod_poly_init(v,p);nmod_poly_init(qq,p);for(size_t i=phase;i<n;i+=4){
#ifdef AS4_THETA_SPLIT_ACCUM128
   std::vector<__int128_t>source_product(2*stride);
   // All partial absolute sums are bounded by p*row_L1<2^124.
   // Only the source product uses128bits; full relation slack remains192.
   for(size_t z:rowentries[i]){const auto&e=entries[z];for(size_t a=0;a<d;++a)source_product[e.t*stride+e.a+a]+=__int128_t(e.small64)*digit[e.c*d+a];}
   for(size_t a=0;a<2*stride;++a)res[2*i*stride+a].sub_signed128(source_product[a]);
#else
   for(size_t z:rowentries[i]){const auto&e=entries[z];
#ifdef AS4_THETA_RESIDUAL192
    if(!e.fast.limbs[1]&&!e.fast.limbs[2])for(size_t a=0;a<d;++a)res[(2*i+e.t)*stride+e.a+a].submul64(e.fast,digit[e.c*d+a]);
    else for(size_t a=0;a<d;++a)res[(2*i+e.t)*stride+e.a+a].submul(e.fast,digit[e.c*d+a]);
#else
    for(size_t a=0;a<d;++a)res[(2*i+e.t)*stride+e.a+a]-=e.value*digit[e.c*d+a];
#endif
   }
#endif
   // Eliminate theta modulo p using ell1 inverse, retaining integral ell slack.
   nmod_poly_zero(v);for(size_t a=0;a<stride;++a)nmod_poly_set_coeff_ui(v,a,mod(res[(2*i+1)*stride+a],p));nmod_poly_rem(v,v,GP);nmod_poly_mulmod(qq,v,IP,GP);
   for(size_t a=0;a<d;++a){U q=nmod_poly_get_coeff_ui(qq,a);if(q)for(size_t t=0;t<2;++t)for(size_t b=0;b<ell[t].size();++b){
#ifdef AS4_THETA_RESIDUAL192
    res[(2*i+t)*stride+a+b].submul(fe[t][b],q);
#else
    res[(2*i+t)*stride+a+b]-=ell[t][b]*q;
#endif
   }}
   // Both polynomial components are now multiples of g modulo p.
   for(size_t t=0;t<2;++t){for(size_t back=stride;back>d;--back){size_t a=back-1;U q=mod(res[(2*i+t)*stride+a],p)*ilc%p;for(size_t b=0;b<=d;++b){
#ifdef AS4_THETA_RESIDUAL192
    res[(2*i+t)*stride+a-d+b].submul(fg[b],q);
#else
    res[(2*i+t)*stride+a-d+b]-=gi[b]*q;
#endif
   }}
    for(size_t a=0;a<stride;++a){require(mod(res[(2*i+t)*stride+a],p)==0,"nondivisible theta-presentation residual");res[(2*i+t)*stride+a]/=p;}}
  }nmod_poly_clear(v);nmod_poly_clear(qq);};
  std::vector<std::future<void>>workers;for(size_t phase=1;phase<4;++phase)workers.push_back(std::async(std::launch::async,[&,phase](){update_rows(phase);}));update_rows(0);for(auto&w:workers)w.get();
  residual_cost+=seconds()-phase_start;
  fmpz_mul_ui(power,power,p);digits=iteration;
  bool checkpoint=(iteration&(iteration-1))==0||iteration==cap;
#ifdef AS4_AGGREGATE_FIELDS
  checkpoint=checkpoint||iteration%256==0;
#endif
  if(checkpoint){
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
   require(!pending_count&&fmpz_equal(batch_power,power),"batched accumulator checkpoint invariant");
#endif
   bool shared=false;
#ifdef AS4_SHARED_DENOMINATOR
   if(fmpz_bits(power)>=128
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
      &&((iteration&(iteration-1))==0||iteration%512==0)
#endif
   ){double before=seconds();fmpz_t hint;fmpz_init(hint);shared=as4_shared_denominator(rat.data(),accum,n*d,power,4,hint);if(!shared&&seconds()<budget)shared=as4_shared_denominator(rat.data(),accum,n*d,power,8,hint);
#ifdef AS4_FQ_EVALUATION
    const size_t large_sample_start=3072;
#else
    const size_t large_sample_start=2048;
#endif
    if(!shared&&!tried16&&iteration>=large_sample_start&&seconds()+45<budget){tried16=true;shared=as4_shared_denominator(rat.data(),accum,n*d,power,16,hint);}fmpz_clear(hint);std::cout<<"SHARED_RECONSTRUCTION_ATTEMPT "<<iteration<<" candidate "<<shared<<" seconds "<<seconds()<<" reconstruction_cost "<<seconds()-before<<std::endl;}
#endif
   // This is only an inexpensive reason to SKIP a costly full candidate
   // reconstruction. Samples never certify any identity or membership.
   if(!shared){if(n*d>128){size_t sample_count=0;fmpq_t trial;fmpq_init(trial);for(size_t z=0;z<64;++z){size_t j=z*(n*d-1)/63;if(fmpq_reconstruct_fmpz(trial,accum+j,power))++sample_count;}fmpq_clear(trial);std::cout<<"RECONSTRUCTION_SAMPLE "<<iteration<<" "<<sample_count<<"/64 seconds "<<seconds()<<" field_cost "<<field_cost<<" residual_cost "<<residual_cost<<std::endl;if(sample_count!=64)continue;}
    size_t count=0;
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
    if(as4_grouped_rational_reconstruct(rat.data(),accum,n,d,power))count=n*d;
    std::cout<<"GROUPED_POLYNOMIAL_DENOMINATOR_RECONSTRUCTION "<<iteration<<" candidate "<<(count==n*d)<<" seconds "<<seconds()<<std::endl;
#endif
    if(!count)for(size_t j=0;j<n*d;++j)if(fmpq_reconstruct_fmpz(&rat[j],accum+j,power))++count;std::cout<<"FIELD_DIXON_DIGITS "<<iteration<<" reconstructed "<<count<<"/"<<n*d<<" seconds "<<seconds()<<" field_cost "<<field_cost<<" residual_cost "<<residual_cost<<std::endl;if(count!=n*d)continue;
   }
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
   {std::ofstream candidate(dir+"/reconstruction_candidate.tsv");for(size_t j=0;j<n*d;++j){char*s=fmpq_get_str(nullptr,10,&rat[j]);candidate<<j<<'\t'<<s<<'\n';flint_free(s);}}
   std::cout<<"UNVERIFIED_CANDIDATE_SAVED_NOT_PROOF seconds "<<seconds()<<std::endl;
#endif
   fmpz_t D,scale;fmpz_init_set_ui(D,1);fmpz_init(scale);for(auto&q:rat)fmpz_lcm(D,D,fmpq_denref(&q));if(fmpz_bits(D)>200000){fmpz_clear(D);fmpz_clear(scale);continue;}
   fmpz*W=_fmpz_vec_init(n*d);fmpz*R=_fmpz_vec_init(2*nr*stride);for(size_t j=0;j<n*d;++j){fmpz_divexact(scale,D,fmpq_denref(&rat[j]));fmpz_mul(W+j,scale,fmpq_numref(&rat[j]));}
   std::atomic<size_t>errors{0};auto exact_rows=[&](size_t phase,size_t workers){fmpz_poly_t poly,poly1,quot;fmpz_poly_init(poly);fmpz_poly_init(poly1);fmpz_poly_init(quot);
    for(size_t i=phase;i<nr;i+=workers){
     for(size_t z:allrowentries[i]){const auto&e=entries[z];for(size_t a=0;a<d;++a)fmpz_addmul(R+(2*i+e.t)*stride+e.a+a,coefs+z,W+e.c*d+a);}
     for(size_t a=0;a<2*stride;++a)fmpz_submul(R+2*i*stride+a,D,B+2*i*stride+a);
     fmpz_poly_zero(poly);fmpz_poly_zero(poly1);for(size_t a=0;a<stride;++a){fmpz_poly_set_coeff_fmpz(poly,a,R+2*i*stride+a);fmpz_poly_set_coeff_fmpz(poly1,a,R+(2*i+1)*stride+a);}fmpz_poly_mul(poly,poly,E1);fmpz_poly_mul(poly1,poly1,E0);fmpz_poly_sub(poly,poly,poly1);if(!fmpz_poly_divides(quot,poly,G))++errors;
    }fmpz_poly_clear(poly);fmpz_poly_clear(poly1);fmpz_poly_clear(quot);
   };
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
   std::vector<std::future<void>>exact_jobs;for(size_t phase=1;phase<4;++phase)exact_jobs.push_back(std::async(std::launch::async,[&,phase](){exact_rows(phase,4);}));exact_rows(0,4);for(auto&job:exact_jobs)job.get();
#else
   exact_rows(0,1);
#endif
   std::cout<<"EXACT_ORIGINAL_FIELD_ROWS errors "<<errors<<"/"<<nr<<" seconds "<<seconds()<<std::endl;
   _fmpz_vec_clear(W,n*d);_fmpz_vec_clear(R,2*nr*stride);fmpz_clear(D);fmpz_clear(scale);if(!errors){passed=true;break;}
  }
 }
 if(passed){
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
  require(std::rename((dir+"/reconstruction_candidate.tsv").c_str(),(dir+"/coordinates.tsv").c_str())==0,"adopt verified candidate rename");
#else
  std::ofstream out(dir+"/coordinates.tsv");for(size_t j=0;j<n*d;++j){char*s=fmpq_get_str(nullptr,10,&rat[j]);out<<j<<'\t'<<s<<'\n';flint_free(s);}
#endif
  std::ofstream status(dir+"/native_status.json");status<<"{\"status\":\"EXACT_THETA_PRESENTATION_ALL_ROWS\",\"digits\":"<<digits<<",\"rows\":"<<nr<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_THETA_ALL495_FIELD_ROWS "<<seconds()<<std::endl;}
 else std::cout<<"FINITE_FIELD_DIXON_BUDGET_EXHAUSTED digits "<<digits<<" seconds "<<seconds()<<std::endl;
#ifdef AS4_THETA_BATCHED_RECONSTRUCTION
 fmpz_clear(batch_power);
#endif
 for(auto&q:rat)fmpq_clear(&q);_fmpz_vec_clear(accum,n*d);_fmpz_vec_clear(coefs,nnz);_fmpz_vec_clear(B,2*nr*stride);fmpz_clear(power);fmpz_poly_clear(G);fmpz_poly_clear(E0);fmpz_poly_clear(E1);nmod_poly_clear(GP);nmod_poly_clear(IP);return passed?0:2;
 }catch(const std::exception&e){std::cerr<<"NO_PROOF_OUTPUT: "<<e.what()<<std::endl;return 1;}}
