// Bounded integer-polynomial Dixon in QQ[k]/g using factored modular fields.
// The residual keeps polynomial slack multiples of the ORIGINAL nonmonic g.
// Only an exact all495-row replay produces a success file.
#include <flint/nmod_mat.h>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <future>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <vector>
#ifdef AS4_BIG_RESIDUAL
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
static UI magnitude(const I&a){if(a<0)return -a;return a;}
static U powmod(U a,U b,U p){U v=1;for(;b;b>>=1,a=a*a%p)if(b&1)v=v*a%p;return v;}
static I integer(const std::string&s){
#ifdef AS4_BIG_RESIDUAL
 require(!s.empty(),"empty integer");I v(s);require(magnitude(v)<(I(1)<<COEFFICIENT_BITS),"multiprecision coefficient4096bit gate");return v;
#else
 bool neg=s[0]=='-';UI v=0;for(size_t i=neg;i<s.size();++i){require(s[i]>='0'&&s[i]<='9',"bad integer text");v=v*10+s[i]-'0';require(v<(UI(1)<<COEFFICIENT_BITS),"coefficient110bit gate");}return neg?-I(v):I(v);
#endif
}
struct Entry{size_t r,c,a;I value;U residue;std::string text;};
struct Step{size_t swap;U inverse;std::vector<U> lower,upper;};
struct Component{
 size_t degree,size,front,core;U p;std::vector<U> h;std::vector<std::vector<U>> powers;std::vector<Step> steps;nmod_mat_t inverse;
 Component(size_t e,size_t n,U prime,std::vector<U> poly,size_t md,size_t cap):degree(e),size(e*n),p(prime),h(std::move(poly)){
  require(size<=6000,"full modular component6000 gate");front=size>cap?size-cap:0;core=size-front;require(front<=1000&&core<=5000,"modular front/core gate");
  powers.assign(md+1,std::vector<U>(degree));powers[0][0]=1;
  for(size_t t=1;t<=md;++t){U top=powers[t-1][degree-1];for(size_t j=0;j<degree;++j)powers[t][j]=((j?powers[t-1][j-1]:0)+p-top*h[j]%p)%p;}
  nmod_mat_init(inverse,core,core,p);
 }
 ~Component(){nmod_mat_clear(inverse);}
 void build(const std::vector<Entry>& entries,const std::vector<int>&positions){
  nmod_mat_t A;nmod_mat_init(A,size,size,p);
  for(const auto&t:entries)if(positions[t.r]>=0){size_t r=positions[t.r];for(size_t b=0;b<degree;++b)for(size_t u=0;u<degree;++u){U &v=nmod_mat_entry(A,r*degree+u,t.c*degree+b);v=(v+t.residue*powers[t.a+b][u])%p;}}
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
 std::vector<U> solve(const std::vector<I>&residual,size_t stride,const std::vector<size_t>&selected,size_t n)const{
  std::vector<U> rhs(size),x(size);
  for(size_t i=0;i<n;++i)for(size_t j=0;j<degree;++j){U sum=0;for(size_t a=0;a<stride;++a)sum+=mod(residual[i*stride+a],p)*powers[a][j];rhs[i*degree+j]=sum%p;}
  for(size_t i=0;i<front;++i){const auto&s=steps[i];std::swap(rhs[i],rhs[s.swap]);rhs[i]=rhs[i]*s.inverse%p;for(size_t h=i+1;h<size;++h)rhs[h]=(rhs[h]+p-s.lower[h-i-1]*rhs[i]%p)%p;}
  for(size_t i=0;i<core;++i){U sum=0;for(size_t j=0;j<core;++j)sum+=nmod_mat_entry(inverse,i,j)*rhs[front+j];x[front+i]=sum%p;}
  for(size_t back=front;back;--back){size_t i=back-1;U sum=0;for(size_t j=i+1;j<size;++j)sum+=steps[i].upper[j-i-1]*x[j];x[i]=(rhs[i]+p-sum%p)%p;}
  return x;
 }
};
int main(int argc,char**argv){try{
 require(argc==2,"usage: factored_field_padic INPUT_DIRECTORY");std::string dir=argv[1];auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 U p;size_t nr,n,d,md,corecap,cap,budget,nnz,nf;std::ifstream header(dir+"/header.txt");header>>p>>nr>>n>>d>>md>>corecap>>cap>>budget>>nnz>>nf;
 require(bool(header)&&p<(1UL<<24)&&p>3&&nr<=1000&&n<=500&&d<=64&&md<=160&&cap<=4096&&budget<=600&&corecap<=5000&&nnz<=1000000&&nf<=64,"finite input gate");size_t stride=md+1;
 std::remove((dir+"/coordinates.tsv").c_str());std::remove((dir+"/native_status.json").c_str());
 std::vector<size_t>selected(n);std::vector<int>positions(nr,-1);std::ifstream rr(dir+"/rows.txt");for(size_t i=0;i<n;++i){rr>>selected[i];require(selected[i]<nr&&positions[selected[i]]<0,"selected rows");positions[selected[i]]=i;}
 fmpz_poly_t G;fmpz_poly_init(G);std::vector<I>gi(d+1);std::vector<U>gp(d+1);std::ifstream gf(dir+"/g.txt");UI gl1=0;
 for(size_t a=0;a<=d;++a){std::string s;gf>>s;gi[a]=integer(s);gp[a]=mod(gi[a],p);gl1+=magnitude(gi[a]);fmpz_t v;fmpz_init(v);fmpz_set_str(v,s.c_str(),10);fmpz_poly_set_coeff_fmpz(G,a,v);fmpz_clear(v);}require(gp[d],"bad leading prime");U ilc=powmod(gp[d],p-2,p);
 std::vector<Entry>entries;entries.reserve(nnz);std::vector<UI>rowbound(nr,0);std::ifstream ef(dir+"/source.txt");
 for(size_t j=0;j<nnz;++j){Entry e;ef>>e.r>>e.c>>e.a>>e.text;require(bool(ef)&&e.r<nr&&e.c<n&&e.a+d-1<=md,"source term");e.value=integer(e.text);e.residue=mod(e.value,p);rowbound[e.r]+=magnitude(e.value);entries.push_back(std::move(e));}
 fmpz*coefs=_fmpz_vec_init(nnz);for(size_t j=0;j<nnz;++j)fmpz_set_str(coefs+j,entries[j].text.c_str(),10);
 std::vector<I>rhs(nr*stride);std::ifstream bf(dir+"/rhs.txt");fmpz*B=_fmpz_vec_init(nr*stride);UI bbound=0;
 for(size_t i=0;i<nr;++i){size_t len;bf>>len;require(len<=stride,"rhs degree");UI bound=0;for(size_t a=0;a<len;++a){std::string s;bf>>s;rhs[i*stride+a]=integer(s);bound+=magnitude(rhs[i*stride+a]);fmpz_set_str(B+i*stride+a,s.c_str(),10);}bbound=std::max(bbound,bound);}
 UI bound=bbound+2*p*(*std::max_element(rowbound.begin(),rowbound.end())+gl1);require(bound<(UI(1)<<RESIDUAL_BITS),"integer residual bit-size gate");
 std::vector<std::unique_ptr<Component>> components;std::ifstream ff(dir+"/factors.txt");size_t sumdegrees=0;for(size_t i=0;i<nf;++i){size_t e;ff>>e;require(e>0&&e<=64,"factor degree");std::vector<U>h(e+1);for(auto&v:h){ff>>v;require(v<p,"factor coefficient");}require(h[e]==1,"monic factor");sumdegrees+=e;components.push_back(std::make_unique<Component>(e,n,p,std::move(h),md,corecap));}require(sumdegrees==d,"factor sum");
 std::vector<std::vector<U>>crt(d,std::vector<U>(d));std::ifstream cf(dir+"/crt.txt");for(auto&row:crt)for(auto&v:row){cf>>v;require(v<p,"CRT coefficient");}
 std::mutex output;auto build=[&](size_t parity){for(size_t i=parity;i<nf;i+=2){components[i]->build(entries,positions);std::lock_guard<std::mutex>lock(output);std::cout<<"COMPONENT_INVERSE_READY degree "<<components[i]->degree<<" core "<<components[i]->core<<" seconds "<<seconds()<<std::endl;require(seconds()<budget,"inverse time gate");}};
 std::cout<<"FACTORED_INVERSES_BEGIN "<<nf<<" seconds "<<seconds()<<std::endl;auto future=std::async(std::launch::async,[&](){build(0);});build(1);future.get();
 std::vector<I>res(n*stride);for(size_t i=0;i<n;++i)for(size_t a=0;a<stride;++a)res[i*stride+a]=rhs[selected[i]*stride+a];
#ifdef AS4_PARALLEL_RESIDUAL
 // Rows have disjoint GMP destinations. Group once; no residual cell is
 // written by two workers, and digit/entry/G data are read-only.
 std::vector<std::vector<size_t>>rowentries(n);
 for(size_t z=0;z<entries.size();++z)if(positions[entries[z].r]>=0)rowentries[positions[entries[z].r]].push_back(z);
#endif
 fmpz*accum=_fmpz_vec_init(n*d);fmpz_t power;fmpz_init_set_ui(power,1);std::vector<fmpq>rat(n*d);for(auto&q:rat)fmpq_init(&q);bool passed=false;size_t digits=0;
 for(size_t iteration=1;iteration<=cap&&seconds()<budget;++iteration){
  std::vector<U>digit(n*d),field(n*d);size_t offset=0;
  for(const auto&c:components){auto xx=c->solve(res,stride,selected,n);for(size_t j=0;j<n;++j)for(size_t a=0;a<c->degree;++a)field[j*d+offset+a]=xx[j*c->degree+a];offset+=c->degree;}
  for(size_t j=0;j<n;++j)for(size_t a=0;a<d;++a){U sum=0;for(size_t b=0;b<d;++b)sum+=field[j*d+b]*crt[b][a];digit[j*d+a]=sum%p;fmpz_addmul_ui(accum+j*d+a,power,digit[j*d+a]);}
#ifdef AS4_PARALLEL_RESIDUAL
  auto update_rows=[&](size_t phase){for(size_t i=phase;i<n;i+=4){
   for(size_t z:rowentries[i]){const auto&e=entries[z];for(size_t a=0;a<d;++a)res[i*stride+e.a+a]-=e.value*digit[e.c*d+a];}
   for(size_t back=stride;back>d;--back){size_t a=back-1;U q=mod(res[i*stride+a],p)*ilc%p;for(size_t b=0;b<=d;++b)res[i*stride+a-d+b]-=gi[b]*q;}
   for(size_t a=0;a<stride;++a){require(res[i*stride+a]%p==0,"nondivisible polynomial Dixon residual");res[i*stride+a]/=p;}
  }};
  std::vector<std::future<void>>workers;for(size_t phase=1;phase<4;++phase)workers.push_back(std::async(std::launch::async,[&,phase](){update_rows(phase);}));update_rows(0);for(auto&w:workers)w.get();
#else
  for(const auto&e:entries)if(positions[e.r]>=0){size_t i=positions[e.r];for(size_t a=0;a<d;++a)res[i*stride+e.a+a]-=e.value*digit[e.c*d+a];}
  for(size_t i=0;i<n;++i){for(size_t back=stride;back>d;--back){size_t a=back-1;U q=mod(res[i*stride+a],p)*ilc%p;for(size_t b=0;b<=d;++b)res[i*stride+a-d+b]-=gi[b]*q;}for(size_t a=0;a<stride;++a){require(res[i*stride+a]%p==0,"nondivisible polynomial Dixon residual");res[i*stride+a]/=p;}}
#endif
  fmpz_mul_ui(power,power,p);digits=iteration;
  if((iteration&(iteration-1))==0||iteration==cap){size_t count=0;for(size_t j=0;j<n*d;++j)if(fmpq_reconstruct_fmpz(&rat[j],accum+j,power))++count;std::cout<<"FIELD_DIXON_DIGITS "<<iteration<<" reconstructed "<<count<<"/"<<n*d<<" seconds "<<seconds()<<std::endl;if(count!=n*d)continue;
   fmpz_t D,scale;fmpz_init_set_ui(D,1);fmpz_init(scale);for(auto&q:rat)fmpz_lcm(D,D,fmpq_denref(&q));if(fmpz_bits(D)>200000){fmpz_clear(D);fmpz_clear(scale);continue;}
   fmpz*W=_fmpz_vec_init(n*d);fmpz*R=_fmpz_vec_init(nr*stride);for(size_t j=0;j<n*d;++j){fmpz_divexact(scale,D,fmpq_denref(&rat[j]));fmpz_mul(W+j,scale,fmpq_numref(&rat[j]));}
   for(size_t z=0;z<nnz;++z){const auto&e=entries[z];for(size_t a=0;a<d;++a)fmpz_addmul(R+e.r*stride+e.a+a,coefs+z,W+e.c*d+a);}
   for(size_t i=0;i<nr*stride;++i)fmpz_submul(R+i,D,B+i);
   fmpz_poly_t poly,quot;fmpz_poly_init(poly);fmpz_poly_init(quot);size_t errors=0;
   for(size_t i=0;i<nr;++i){fmpz_poly_zero(poly);for(size_t a=0;a<stride;++a)fmpz_poly_set_coeff_fmpz(poly,a,R+i*stride+a);if(!fmpz_poly_divides(quot,poly,G))++errors;}
   std::cout<<"EXACT_ORIGINAL_FIELD_ROWS errors "<<errors<<"/"<<nr<<" seconds "<<seconds()<<std::endl;
   fmpz_poly_clear(poly);fmpz_poly_clear(quot);_fmpz_vec_clear(W,n*d);_fmpz_vec_clear(R,nr*stride);fmpz_clear(D);fmpz_clear(scale);if(!errors){passed=true;break;}
  }
 }
 if(passed){std::ofstream out(dir+"/coordinates.tsv");for(size_t j=0;j<n*d;++j){char*s=fmpq_get_str(nullptr,10,&rat[j]);out<<j<<'\t'<<s<<'\n';flint_free(s);}std::ofstream status(dir+"/native_status.json");status<<"{\"status\":\"EXACT_ORIGINAL_FIELD_ALL_ROWS\",\"digits\":"<<digits<<",\"rows\":"<<nr<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_ORIGINAL_ALL495_FIELD_ROWS "<<seconds()<<std::endl;}
 else std::cout<<"FINITE_FIELD_DIXON_BUDGET_EXHAUSTED digits "<<digits<<" seconds "<<seconds()<<std::endl;
 for(auto&q:rat)fmpq_clear(&q);_fmpz_vec_clear(accum,n*d);_fmpz_vec_clear(coefs,nnz);_fmpz_vec_clear(B,nr*stride);fmpz_clear(power);fmpz_poly_clear(G);return passed?0:2;
 }catch(const std::exception&e){std::cerr<<"NO_PROOF_OUTPUT: "<<e.what()<<std::endl;return 1;}}
