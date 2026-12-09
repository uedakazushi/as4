#define main original_firefly_reconstruction_entry
#include "5896_conditional_reconstruct.cpp"
#undef main
#include <flint/fmpq.h>
#include <flint/ulong_extras.h>
#include <cstdio>
struct ZG {fmpz_t v;ZG(){fmpz_init(v);}ZG(ZG&&a)noexcept{fmpz_init(v);fmpz_swap(v,a.v);}~ZG(){fmpz_clear(v);}};
struct QG {fmpq_t v;QG(){fmpq_init(v);}QG(QG&&a)noexcept{fmpq_init(v);fmpq_swap(v,a.v);}~QG(){fmpq_clear(v);}};
std::string iz(const fmpz_t a){char*p=fmpz_get_str(nullptr,10,a);std::string s(p);flint_free(p);return s;}
std::string rq(const fmpq_t q){return iz(fmpq_numref(q))+"/"+iz(fmpq_denref(q));}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"gaussian_matrix proposal_two_rational_components report [maxprimes128]\n";return 2;}
 auto data=load(argv[1]);if(data.maxexp[0]>1||data.maxexp[1]||data.maxexp[2])throw std::runtime_error("Gaussian source must have i degree <=1");
 unsigned nf=data.n*data.nt,maxprimes=argc>4?std::stoul(argv[4]):128;Box box(data);std::vector<ZG>crt(2*nf);std::vector<QG>candidate(2*nf);fmpz_t modulus;fmpz_init_set_ui(modulus,1);unsigned used=0;bool have=false;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 for(unsigned pi=0;pi<maxprimes;pi++){
  ulong prime=n_nextprime((1UL<<61)+1000000UL*(pi+1),1);while(prime%4!=1)prime=n_nextprime(prime+1,1);ulong root=n_sqrtmod(prime-1,prime);if(!root)throw std::runtime_error("missing Gaussian prime root");
  FFInt::set_new_prime(prime);std::vector<FFInt>plus,minus;
  try{plus=box({FFInt(root),FFInt(0)});minus=box({FFInt(prime-root),FFInt(0)});}catch(const std::exception&e){std::cerr<<"SKIP_BAD_GAUSSIAN_MINOR_PRIME "<<prime<<" "<<e.what()<<std::endl;continue;}
  if(plus.size()!=nf||minus.size()!=nf)throw std::runtime_error("Gaussian function count");
  std::vector<FFInt>components;components.reserve(2*nf);FFInt inv2=FFInt(1)/FFInt(2),inv2root=FFInt(1)/(FFInt(2)*FFInt(root));
  for(unsigned j=0;j<nf;j++){components.push_back((plus[j]+minus[j])*inv2);components.push_back((plus[j]-minus[j])*inv2root);}
  if(have){
   bool confirmed=true;
   for(unsigned j=0;j<2*nf;j++){ulong den=fmpz_fdiv_ui(fmpq_denref(candidate[j].v),prime);if(!den||(FFInt(fmpz_fdiv_ui(fmpq_numref(candidate[j].v),prime))/FFInt(den))!=components[j]){confirmed=false;break;}}
   if(confirmed){
    std::string dest=argv[2],temp=dest+".partial";std::ofstream out(temp);for(unsigned j=0;j<nf;j++)out<<rq(candidate[2*j].v)<<" "<<rq(candidate[2*j+1].v)<<"\n";out.close();if(!out||std::rename(temp.c_str(),dest.c_str()))throw std::runtime_error("Gaussian atomic proposal write");
    std::ofstream report(argv[3]);report<<"{\"status\":\"UNTRUSTED_QQ_I_CONSTANT_PROPOSALS_BOTH_EMBEDDINGS_CRT_AND_INDEPENDENT_PRIME_CONFIRMED_NOT_MEMBERSHIP_PROOF\",\"combined_basis_size\":"<<data.n<<",\"targets\":"<<data.nt<<",\"Gaussian_functions\":"<<nf<<",\"rational_components\":"<<2*nf<<",\"crt_primes\":"<<used<<",\"independent_confirming_prime\":"<<prime<<",\"confirming_root_i\":"<<root<<",\"two_matrix_probes_per_prime\":true,\"seconds\":"<<seconds()<<"}\n";std::cout<<"UNTRUSTED_GAUSSIAN_RATIONAL_PROPOSALS_RETURNED "<<nf<<" primes "<<used<<"+1 seconds "<<seconds()<<std::endl;return 0;
   }
   std::cout<<"GAUSSIAN_RECONSTRUCTION_REJECTED_BY_NEW_PRIME "<<prime<<std::endl;have=false;
  }
  for(unsigned j=0;j<2*nf;j++){if(!used)fmpz_set_ui(crt[j].v,components[j].n);else fmpz_CRT_ui(crt[j].v,crt[j].v,modulus,components[j].n,prime,0);}
  fmpz_mul_ui(modulus,modulus,prime);used++;
  if(used>=2){unsigned reconstructed=0;for(unsigned j=0;j<2*nf;j++){if(!fmpq_reconstruct_fmpz(candidate[j].v,crt[j].v,modulus))break;reconstructed++;}have=reconstructed==2*nf;std::cout<<"GAUSSIAN_RATIONAL_RECONSTRUCTION primes "<<used<<" bits "<<fmpz_bits(modulus)<<" components "<<reconstructed<<"/"<<2*nf<<" all "<<have<<" seconds "<<seconds()<<std::endl;}
 }
 throw std::runtime_error("Gaussian CRT prime limit exhausted");
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
