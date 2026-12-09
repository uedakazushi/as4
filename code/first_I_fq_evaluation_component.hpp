// Exact evaluation/interpolation implementation of inverse action in Fp[z]/h.
// A polynomial product of degree<=2e-2 is determined at2e-1 distinct points.
// Store evaluations in uint32_t: n*n*(2e-1)*4 < n*n*e*8 bytes, preserving
// the previous25m uint64_t coefficient-storage budget (no gate increase).
#include <flint/fq_nmod_mat.h>
struct Component{
 size_t degree,size,front=0,core,length;U p;std::vector<U>h,interpolation;std::vector<uint32_t>evaluated_inverse;std::vector<std::vector<std::vector<U>>>powers;
 Component(size_t e,size_t n,U prime,std::vector<U>poly,size_t md,size_t cap,const std::vector<U>&ell0,const std::vector<U>&ell1):degree(e),size(n),core(n),length(2*e-1),p(prime),h(std::move(poly)){
  require(n<=500&&e<=64&&n*n*e<=cap*cap,"compressed Fq coefficient-storage gate");
  require(length<=p&&p<(1UL<<24),"distinct interpolation points and uint32 residue gate");
  require(n*n*length*sizeof(uint32_t)<=n*n*e*sizeof(U),"evaluation inverse byte-storage gate");
  powers.assign(2,std::vector<std::vector<U>>(md+1,std::vector<U>(degree)));powers[0][0][0]=1;
  nmod_poly_t H,L0,L1,T;nmod_poly_init(H,p);nmod_poly_init(L0,p);nmod_poly_init(L1,p);nmod_poly_init(T,p);
  for(size_t j=0;j<h.size();++j)nmod_poly_set_coeff_ui(H,j,h[j]);
  for(size_t j=0;j<ell0.size();++j)nmod_poly_set_coeff_ui(L0,j,ell0[j]);
  for(size_t j=0;j<ell1.size();++j)nmod_poly_set_coeff_ui(L1,j,ell1[j]);
  nmod_poly_rem(L0,L0,H);nmod_poly_rem(L1,L1,H);require(nmod_poly_invmod(T,L1,H),"ell1 not invertible modulo field factor");nmod_poly_mulmod(T,T,L0,H);nmod_poly_neg(T,T);
  for(size_t j=0;j<degree;++j)powers[1][0][j]=nmod_poly_get_coeff_ui(T,j);
  nmod_poly_clear(H);nmod_poly_clear(L0);nmod_poly_clear(L1);nmod_poly_clear(T);
  for(size_t t=0;t<2;++t)for(size_t a=1;a<=md;++a){U top=powers[t][a-1][degree-1];for(size_t j=0;j<degree;++j)powers[t][a][j]=((j?powers[t][a-1][j-1]:0)+p-top*h[j]%p)%p;}
  nmod_mat_t V,W;nmod_mat_init(V,length,length,p);nmod_mat_init(W,length,length,p);
  for(size_t t=0;t<length;++t){U v=1;for(size_t j=0;j<length;++j){nmod_mat_entry(V,t,j)=v;v=v*t%p;}}
  require(nmod_mat_inv(W,V),"Vandermonde interpolation inverse");interpolation.resize(length*length);
  for(size_t i=0;i<length;++i)for(size_t j=0;j<length;++j)interpolation[i*length+j]=nmod_mat_entry(W,i,j);
  nmod_mat_clear(V);nmod_mat_clear(W);
 }
 void build(const std::vector<Entry>&entries,const std::vector<int>&positions){
  nmod_poly_t H;nmod_poly_init(H,p);for(size_t j=0;j<h.size();++j)nmod_poly_set_coeff_ui(H,j,h[j]);fq_nmod_ctx_t ctx;fq_nmod_ctx_init_modulus(ctx,H,"z");
  fq_nmod_mat_t A,B;fq_nmod_mat_init(A,size,size,ctx);fq_nmod_mat_init(B,size,size,ctx);
  for(const auto&e:entries)if(positions[e.r]>=0){auto v=fq_nmod_mat_entry(A,positions[e.r],e.c);for(size_t a=0;a<degree;++a)nmod_poly_set_coeff_ui(v,a,(nmod_poly_get_coeff_ui(v,a)+e.residue*powers[e.t][e.a][a])%p);}
  require(fq_nmod_mat_inv(B,A,ctx),"bad prime: compressed field matrix singular");fq_nmod_mat_clear(A,ctx);
  evaluated_inverse.resize(size*size*length);
  for(size_t i=0;i<size;++i)for(size_t j=0;j<size;++j){auto v=fq_nmod_mat_entry(B,i,j);for(size_t t=0;t<length;++t)evaluated_inverse[(t*size+i)*size+j]=nmod_poly_evaluate_nmod(v,t);}
  fq_nmod_mat_clear(B,ctx);fq_nmod_ctx_clear(ctx);nmod_poly_clear(H);
 }
 std::vector<U> solve(const std::vector<U>&residual,size_t stride,const std::vector<size_t>&selected,size_t n)const{
  std::vector<U>rhs(n*degree),evaluation(n*length),values(n*length),out(n*degree);
  for(size_t i=0;i<n;++i)for(size_t a=0;a<degree;++a){U sum=0;for(size_t t=0;t<2;++t)for(size_t b=0;b<stride;++b)sum+=residual[(2*i+t)*stride+b]*powers[t][b][a];rhs[i*degree+a]=sum%p;}
  for(size_t t=0;t<length;++t)for(size_t j=0;j<n;++j){U v=0;for(size_t b=degree;b;--b)v=(v*t+rhs[j*degree+b-1])%p;evaluation[t*n+j]=v;}
  // Each sum has n<=500 products <2^48, hence is strictly below2^57.
  auto rows=[&](size_t phase,size_t workers){for(size_t i=phase;i<n;i+=workers){
   for(size_t t=0;t<length;++t){U sum=0;const uint32_t*row=evaluated_inverse.data()+(t*n+i)*n;const U*v=evaluation.data()+t*n;for(size_t j=0;j<n;++j)sum+=U(row[j])*v[j];values[i*length+t]=sum%p;}
   std::vector<U>v(length);
   for(size_t a=0;a<length;++a){U sum=0;for(size_t t=0;t<length;++t)sum+=interpolation[a*length+t]*values[i*length+t];v[a]=sum%p;}
   for(size_t back=length;back>degree;--back){size_t a=back-1;U q=v[a];for(size_t b=0;b<degree;++b)v[a-degree+b]=(v[a-degree+b]+p-q*h[b]%p)%p;}
   for(size_t a=0;a<degree;++a)out[i*degree+a]=v[a];
  }};
  if(n*n*length>=1000000){std::vector<std::future<void>>jobs;for(size_t phase=1;phase<4;++phase)jobs.push_back(std::async(std::launch::async,[&,phase](){rows(phase,4);}));rows(0,4);for(auto&job:jobs)job.get();}
  else rows(0,1);
  return out;
 }
};
