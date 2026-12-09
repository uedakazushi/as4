#define main original_firefly_reconstruction_entry
#include "5896_conditional_reconstruct.cpp"
#undef main
#include <flint/nmod_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/ulong_extras.h>
#include <omp.h>
#include <cstdio>
struct NP {nmod_poly_t p;NP(ulong prime){nmod_poly_init(p,prime);}~NP(){nmod_poly_clear(p);}};
struct ZZ {fmpz_t v;ZZ(){fmpz_init(v);}ZZ(ZZ&&a)noexcept{fmpz_init(v);fmpz_swap(v,a.v);}~ZZ(){fmpz_clear(v);}};
struct QQrat {fmpq_t v;QQrat(){fmpq_init(v);}QQrat(QQrat&&a)noexcept{fmpq_init(v);fmpq_swap(v,a.v);}~QQrat(){fmpq_clear(v);}};
void rational_interpolate(nmod_poly_t num,nmod_poly_t den,const std::vector<ulong>&xs,const std::vector<ulong>&ys,size_t n,ulong prime){
 bool allzero=true;for(size_t i=0;i<n;i++)if(ys[i]){allzero=false;break;}
 if(allzero){nmod_poly_zero(num);nmod_poly_one(den);return;}
 NP r0(prime),r1(prime),r2(prime),t0(prime),t1(prime),t2(prime),q(prime),tmp(prime),g(prime);
 nmod_poly_product_roots_nmod_vec(r0.p,xs.data(),n);nmod_poly_interpolate_nmod_vec(r1.p,xs.data(),ys.data(),n);nmod_poly_one(t1.p);
 while(nmod_poly_degree(r1.p)>(slong)((n-1)/2)){
  if(nmod_poly_is_zero(r1.p))throw std::runtime_error("zero rational remainder");
  nmod_poly_divrem(q.p,r2.p,r0.p,r1.p);nmod_poly_mul(tmp.p,q.p,t1.p);nmod_poly_sub(t2.p,t0.p,tmp.p);
  nmod_poly_swap(r0.p,r1.p);nmod_poly_swap(r1.p,r2.p);nmod_poly_swap(t0.p,t1.p);nmod_poly_swap(t1.p,t2.p);
 }
 nmod_poly_gcd(g.p,r1.p,t1.p);nmod_poly_div(num,r1.p,g.p);nmod_poly_div(den,t1.p,g.p);
 if(nmod_poly_is_zero(den))throw std::runtime_error("zero rational denominator");
 ulong lead=nmod_poly_get_coeff_ui(den,nmod_poly_degree(den));ulong inv=n_invmod(lead,prime);nmod_poly_scalar_mul_nmod(num,num,inv);nmod_poly_scalar_mul_nmod(den,den,inv);
}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"input output-proposal report [nodes=513] [maxprimes=32]\n";return 2;}
 auto data=load(argv[1]);if(data.maxexp[1]||data.maxexp[2])throw std::runtime_error("source must be truly univariate");
 const unsigned nf=data.n*data.nt;unsigned nodes=argc>4?std::stoul(argv[4]):513;unsigned maxprimes=argc>5?std::stoul(argv[5]):32;
 Box box(data);auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::vector<std::pair<long,long>>degree;std::vector<size_t>offset;std::vector<ZZ>crt;std::vector<QQrat>candidate;bool have_candidate=false;fmpz_t modulus;fmpz_init_set_ui(modulus,1);unsigned accepted=0,probes=0;
 for(unsigned pi=0;pi<maxprimes;pi++){
  ulong prime=n_nextprime((1UL<<61)+1000000UL*(pi+1),1);FFInt::set_new_prime(prime);std::vector<ulong>xs;std::vector<std::vector<ulong>>ys(nf);ulong next=2;
  while(xs.size()<nodes+16){
   try{
    auto values=box({FFInt(next),FFInt(0)});if(values.size()!=nf)throw std::runtime_error("output count");xs.push_back(next);for(unsigned j=0;j<nf;j++)ys[j].push_back(values[j].n);probes++;
   }catch(const std::exception&e){std::cerr<<"SKIP_SINGULAR_NODE "<<prime<<" "<<next<<" "<<e.what()<<std::endl;}
   next++;if(next>10000)throw std::runtime_error("excessive singular nodes");
  }
  std::vector<std::pair<long,long>>deg(nf);std::vector<std::vector<ulong>>coeffs(nf);std::atomic<bool>valid(true);
  #pragma omp parallel for num_threads(4) schedule(dynamic,1)
  for(int j=0;j<(int)nf;j++){
   try{
    NP num(prime),den(prime);rational_interpolate(num.p,den.p,xs,ys[j],nodes,prime);long a=nmod_poly_degree(num.p),b=nmod_poly_degree(den.p);deg[j]={a,b};
    if(a+b>=(long)nodes-4){valid=false;continue;}
    for(size_t t=0;t<xs.size();t++){
     ulong n=nmod_poly_evaluate_nmod(num.p,xs[t]),d=nmod_poly_evaluate_nmod(den.p,xs[t]);
     if(!d||n!=(FFInt(ys[j][t])*FFInt(d)).n){valid=false;break;}
    }
    auto&v=coeffs[j];v.reserve(a+b+2);for(long t=0;t<=a;t++)v.push_back(nmod_poly_get_coeff_ui(num.p,t));for(long t=0;t<=b;t++)v.push_back(nmod_poly_get_coeff_ui(den.p,t));
   }catch(...){valid=false;}
  }
  if(!valid){std::cerr<<"INTERPOLATION_PROFILE_OR_ALL16_HOLDOUT_REJECT "<<prime<<" nodes "<<nodes<<std::endl;return 3;}
  std::cout<<"PASS_ALL_FUNCTIONS_PRIME_INTERPOLATION_HOLDOUT "<<prime<<" functions "<<nf<<" nodes "<<nodes<<" seconds "<<seconds()<<std::endl;
  if(degree.empty()){
   degree=deg;size_t total=0;for(auto d:degree){offset.push_back(total);total+=d.first+d.second+2;}offset.push_back(total);crt.resize(total);
   std::cout<<"COEFFICIENT_LAYOUT "<<total<<" max_num "<<std::max_element(degree.begin(),degree.end(),[](auto a,auto b){return a.first<b.first;})->first<<" max_den "<<std::max_element(degree.begin(),degree.end(),[](auto a,auto b){return a.second<b.second;})->second<<std::endl;
  }else if(degree!=deg){std::cerr<<"BAD_PRIME_DEGREE_PROFILE_SKIPPED "<<prime<<std::endl;continue;}
  if(have_candidate){
   bool confirmed=true;
   for(unsigned j=0;j<nf&&confirmed;j++)for(size_t h=0;h<coeffs[j].size();h++){
    auto&c=candidate[offset[j]+h];ulong dn=fmpz_fdiv_ui(fmpq_denref(c.v),prime);
    if(!dn||(FFInt(fmpz_fdiv_ui(fmpq_numref(c.v),prime))/FFInt(dn)).n!=coeffs[j][h]){confirmed=false;break;}
   }
   if(confirmed){
    std::string dest=argv[2],temporary=dest+".partial";std::ofstream out(temporary);size_t at=0;
    for(unsigned j=0;j<nf;j++){
     fmpq_poly_t num,den;fmpq_poly_init(num);fmpq_poly_init(den);
     for(long h=0;h<=degree[j].first;h++)fmpq_poly_set_coeff_fmpq(num,h,candidate[at++].v);
     for(long h=0;h<=degree[j].second;h++)fmpq_poly_set_coeff_fmpq(den,h,candidate[at++].v);
     char*ns=fmpq_poly_get_str_pretty(num,"k");char*ds=fmpq_poly_get_str_pretty(den,"k");out<<"("<<ns<<")/("<<ds<<");\n";flint_free(ns);flint_free(ds);fmpq_poly_clear(num);fmpq_poly_clear(den);
    }
    out.close();if(!out||at!=candidate.size()||std::rename(temporary.c_str(),dest.c_str()))throw std::runtime_error("proposal atomic output");
    std::ofstream report(argv[3]);report<<"{\"status\":\"UNTRUSTED_NATIVE_UNIVARIATE_RATIONAL_PROPOSALS_WITH_INDEPENDENT_PRIME_CONFIRMATION_NOT_MEMBERSHIP_PROOF\",\"functions\":"<<nf<<",\"accepted_crt_primes\":"<<accepted<<",\"independent_confirming_prime\":"<<prime<<",\"nodes_per_prime\":"<<nodes<<",\"all16_holdouts_per_function\":true,\"all_coefficient_prime_confirmation\":true,\"coefficient_count\":"<<candidate.size()<<",\"probes\":"<<probes<<",\"seconds\":"<<seconds()<<"}\n";
    std::cout<<"UNTRUSTED_UNIVARIATE_PROPOSALS_RETURNED "<<nf<<" seconds "<<seconds()<<std::endl;return 0;
   }
   std::cout<<"RATIONAL_RECONSTRUCTION_CANDIDATE_REJECTED_BY_INDEPENDENT_PRIME "<<prime<<std::endl;have_candidate=false;
  }
  for(unsigned j=0;j<nf;j++)for(size_t h=0;h<coeffs[j].size();h++){
   auto&z=crt[offset[j]+h];if(!accepted)fmpz_set_ui(z.v,coeffs[j][h]);else fmpz_CRT_ui(z.v,z.v,modulus,coeffs[j][h],prime,0);
  }
  fmpz_mul_ui(modulus,modulus,prime);accepted++;
  if(accepted>=2){
   candidate.clear();candidate.resize(crt.size());bool all=true;size_t progress=0;
   for(size_t h=0;h<crt.size();h++){if(!fmpq_reconstruct_fmpz(candidate[h].v,crt[h].v,modulus)){all=false;break;}progress++;}
   std::cout<<"RATIONAL_RECONSTRUCTION_PROGRESS primes "<<accepted<<" modulus_bits "<<fmpz_bits(modulus)<<" coefficients "<<progress<<"/"<<crt.size()<<" all "<<all<<" seconds "<<seconds()<<std::endl;have_candidate=all;
  }
 }
 throw std::runtime_error("CRT prime limit exhausted");
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
