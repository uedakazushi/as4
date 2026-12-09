// Compressed finite-extension matrix inverse. No (n*e)-square matrix is
// constructed: storage is n*n*e residues, and solve uses convolution.
// Used only by the explicitly selected extension-matrix theta driver.
#include <flint/fq_nmod_mat.h>
#ifdef AS4_FQ_AVX2
#include <immintrin.h>
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
struct Component{
 size_t degree,size,front=0,core;U p;std::vector<U>h,inv;std::vector<std::vector<std::vector<U>>>powers;
 Component(size_t e,size_t n,U prime,std::vector<U>poly,size_t md,size_t cap,const std::vector<U>&ell0,const std::vector<U>&ell1):degree(e),size(n),core(n),p(prime),h(std::move(poly)){
  require(n<=500&&e<=64&&n*n*e<=cap*cap,"compressed Fq coefficient-storage gate");
  powers.assign(2,std::vector<std::vector<U>>(md+1,std::vector<U>(degree)));powers[0][0][0]=1;
  nmod_poly_t H,L0,L1,T;nmod_poly_init(H,p);nmod_poly_init(L0,p);nmod_poly_init(L1,p);nmod_poly_init(T,p);
  for(size_t j=0;j<h.size();++j)nmod_poly_set_coeff_ui(H,j,h[j]);
  for(size_t j=0;j<ell0.size();++j)nmod_poly_set_coeff_ui(L0,j,ell0[j]);
  for(size_t j=0;j<ell1.size();++j)nmod_poly_set_coeff_ui(L1,j,ell1[j]);
  nmod_poly_rem(L0,L0,H);nmod_poly_rem(L1,L1,H);require(nmod_poly_invmod(T,L1,H),"ell1 not invertible modulo field factor");nmod_poly_mulmod(T,T,L0,H);nmod_poly_neg(T,T);
  for(size_t j=0;j<degree;++j)powers[1][0][j]=nmod_poly_get_coeff_ui(T,j);
  nmod_poly_clear(H);nmod_poly_clear(L0);nmod_poly_clear(L1);nmod_poly_clear(T);
  for(size_t t=0;t<2;++t)for(size_t a=1;a<=md;++a){U top=powers[t][a-1][degree-1];for(size_t j=0;j<degree;++j)powers[t][a][j]=((j?powers[t][a-1][j-1]:0)+p-top*h[j]%p)%p;}
 }
 void build(const std::vector<Entry>&entries,const std::vector<int>&positions){
  nmod_poly_t H;nmod_poly_init(H,p);for(size_t j=0;j<h.size();++j)nmod_poly_set_coeff_ui(H,j,h[j]);fq_nmod_ctx_t ctx;fq_nmod_ctx_init_modulus(ctx,H,"z");
  fq_nmod_mat_t A,B;fq_nmod_mat_init(A,size,size,ctx);fq_nmod_mat_init(B,size,size,ctx);
  for(const auto&e:entries)if(positions[e.r]>=0){auto v=fq_nmod_mat_entry(A,positions[e.r],e.c);for(size_t a=0;a<degree;++a)nmod_poly_set_coeff_ui(v,a,(nmod_poly_get_coeff_ui(v,a)+e.residue*powers[e.t][e.a][a])%p);}
  require(fq_nmod_mat_inv(B,A,ctx),"bad prime: compressed field matrix singular");inv.resize(size*size*degree);
  for(size_t i=0;i<size;++i)for(size_t j=0;j<size;++j)for(size_t a=0;a<degree;++a)inv[(i*size+j)*degree+a]=nmod_poly_get_coeff_ui(fq_nmod_mat_entry(B,i,j),a);
  fq_nmod_mat_clear(A,ctx);fq_nmod_mat_clear(B,ctx);fq_nmod_ctx_clear(ctx);nmod_poly_clear(H);
 }
 std::vector<U> solve(const std::vector<U>&residual,size_t stride,const std::vector<size_t>&selected,size_t n)const{
  std::vector<U>rhs(n*degree),out(n*degree);
  for(size_t i=0;i<n;++i)for(size_t a=0;a<degree;++a){U sum=0;for(size_t t=0;t<2;++t)for(size_t b=0;b<stride;++b)sum+=residual[(2*i+t)*stride+b]*powers[t][b][a];rhs[i*degree+a]=sum%p;}
  // Each convolution coefficient has <=n*degree<=32000 summands;
  // p<2^24 gives a strict bound below2^63 before reducing modulo p.
  auto rows=[&](size_t phase,size_t workers){for(size_t i=phase;i<n;i+=workers){std::vector<U>v(2*degree-1);
   for(size_t j=0;j<n;++j)for(size_t a=0;a<degree;++a){U c=inv[(i*n+j)*degree+a];if(c){size_t b=0;
#ifdef AS4_FQ_AVX2
    // c,rhs<p<2^24: multiplying the low32 bits is the FULL product.
    // Four independent64-bit sums stay below2^63 by the scalar bound.
    __m256i cc=_mm256_set1_epi64x(c);
    for(;b+4<=degree;b+=4){__m256i rr=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(rhs.data()+j*degree+b));__m256i vv=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(v.data()+a+b));vv=_mm256_add_epi64(vv,_mm256_mul_epu32(cc,rr));_mm256_storeu_si256(reinterpret_cast<__m256i*>(v.data()+a+b),vv);}
#endif
    for(;b<degree;++b)v[a+b]+=c*rhs[j*degree+b];
   }}
   for(auto&c:v)c%=p;
   for(size_t back=v.size();back>degree;--back){size_t a=back-1;U q=v[a];for(size_t b=0;b<degree;++b)v[a-degree+b]=(v[a-degree+b]+p-q*h[b]%p)%p;}
   for(size_t a=0;a<degree;++a)out[i*degree+a]=v[a];
  }};
  if(n*n*degree*degree>=10000000){std::vector<std::future<void>>jobs;for(size_t phase=1;phase<4;++phase)jobs.push_back(std::async(std::launch::async,[&,phase](){rows(phase,4);}));rows(0,4);for(auto&job:jobs)job.get();}
  else rows(0,1);
  return out;
 }
};
#ifdef AS4_FQ_AVX2
#pragma GCC pop_options
#endif
