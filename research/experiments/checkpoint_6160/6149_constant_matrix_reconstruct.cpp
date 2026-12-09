#define main original_firefly_reconstruction_entry
#include "5896_conditional_reconstruct.cpp"
#undef main
#include <flint/fmpq.h>
#include <flint/ulong_extras.h>
#include <cstdio>
struct ZZc {fmpz_t v;ZZc(){fmpz_init(v);}ZZc(ZZc&&a)noexcept{fmpz_init(v);fmpz_swap(v,a.v);}~ZZc(){fmpz_clear(v);}};
struct Qc {fmpq_t v;Qc(){fmpq_init(v);}Qc(Qc&&a)noexcept{fmpq_init(v);fmpq_swap(v,a.v);}~Qc(){fmpq_clear(v);}};
std::string integer_text(const fmpz_t a){char*p=fmpz_get_str(nullptr,10,a);std::string s(p);flint_free(p);return s;}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"constant_matrix proposal report [maxprimes128]\n";return 2;}
 auto data=load(argv[1]);if(data.maxexp[0]||data.maxexp[1]||data.maxexp[2])throw std::runtime_error("NOT_A_CONSTANT_SOURCE_MATRIX");
 unsigned nf=data.n*data.nt,maxprimes=argc>4?std::stoul(argv[4]):128;Box box(data);std::vector<ZZc>crt(nf);std::vector<Qc>candidate(nf);fmpz_t modulus;fmpz_init_set_ui(modulus,1);unsigned used=0;bool have=false;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 for(unsigned pi=0;pi<maxprimes;pi++){
  ulong prime=n_nextprime((1UL<<61)+1000000UL*(pi+1),1);FFInt::set_new_prime(prime);std::vector<FFInt>v;
  try{v=box({FFInt(0),FFInt(0)});}catch(const std::exception&e){std::cerr<<"SKIP_BAD_CONSTANT_MINOR_PRIME "<<prime<<" "<<e.what()<<std::endl;continue;}
  if(v.size()!=nf)throw std::runtime_error("constant function count");
  if(have){
   bool confirmed=true;
   for(unsigned j=0;j<nf;j++){ulong den=fmpz_fdiv_ui(fmpq_denref(candidate[j].v),prime);if(!den||(FFInt(fmpz_fdiv_ui(fmpq_numref(candidate[j].v),prime))/FFInt(den))!=v[j]){confirmed=false;break;}}
   if(confirmed){
    std::string dest=argv[2],temp=dest+".partial";std::ofstream out(temp);for(auto&q:candidate)out<<"("<<integer_text(fmpq_numref(q.v))<<")/("<<integer_text(fmpq_denref(q.v))<<");\n";out.close();if(!out||std::rename(temp.c_str(),dest.c_str()))throw std::runtime_error("constant proposal atomic write");
    std::ofstream report(argv[3]);report<<"{\"status\":\"UNTRUSTED_CONSTANT_QQ_RATIONAL_PROPOSALS_CRT_AND_ALL_FUNCTIONS_INDEPENDENT_PRIME_CONFIRMED_NOT_MEMBERSHIP_PROOF\",\"combined_basis_size\":"<<data.n<<",\"targets\":"<<data.nt<<",\"functions\":"<<nf<<",\"crt_primes\":"<<used<<",\"independent_confirming_prime\":"<<prime<<",\"one_matrix_probe_per_prime\":true,\"seconds\":"<<seconds()<<"}\n";std::cout<<"UNTRUSTED_CONSTANT_RATIONAL_PROPOSALS_RETURNED "<<nf<<" primes "<<used<<"+1 seconds "<<seconds()<<std::endl;return 0;
   }
   std::cout<<"CONSTANT_RECONSTRUCTION_REJECTED_BY_NEW_PRIME "<<prime<<std::endl;have=false;
  }
  for(unsigned j=0;j<nf;j++){if(!used)fmpz_set_ui(crt[j].v,v[j].n);else fmpz_CRT_ui(crt[j].v,crt[j].v,modulus,v[j].n,prime,0);}
  fmpz_mul_ui(modulus,modulus,prime);used++;
  if(used>=2){unsigned reconstructed=0;for(unsigned j=0;j<nf;j++){if(!fmpq_reconstruct_fmpz(candidate[j].v,crt[j].v,modulus))break;reconstructed++;}have=reconstructed==nf;std::cout<<"CONSTANT_RATIONAL_RECONSTRUCTION primes "<<used<<" bits "<<fmpz_bits(modulus)<<" coefficients "<<reconstructed<<"/"<<nf<<" all "<<have<<" seconds "<<seconds()<<std::endl;}
 }
 throw std::runtime_error("constant CRT prime limit exhausted");
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
