// Different finite computation: a polynomial determinant, not RF membership.
// One prime,304-square,120seconds,2GiB,2m input coefficients,40000bits.
#include <flint/nmod_poly_mat.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <fstream>
#include <iostream>
#include <string>
#include <chrono>
#include <unistd.h>
#include <sys/resource.h>
int main(int argc,char**argv){
 if(argc!=4)return 2;alarm(120);struct rlimit lim={2ULL<<30,2ULL<<30};if(setrlimit(RLIMIT_AS,&lim))return 3;
 auto start=std::chrono::steady_clock::now();std::ifstream in(argv[1]);long n;in>>n;if(n<1||n>304)return 4;ulong prime=std::stoul(argv[3]);
 nmod_poly_mat_t A;nmod_poly_mat_init(A,n,n,prime);fmpz_t tmp;fmpz_init(tmp);long count=0;
 for(long i=0;i<n;i++)for(long j=0;j<n;j++){
  long len;in>>len;if(!in||len<0||len>1024)return 5;count+=len;if(count>2000000)return 6;
  for(long e=0;e<len;e++){std::string s;in>>s;if(!in||fmpz_set_str(tmp,s.c_str(),10)||fmpz_bits(tmp)>40000)return 7;nmod_poly_set_coeff_ui(nmod_poly_mat_entry(A,i,j),e,fmpz_fdiv_ui(tmp,prime));}
 }
 std::cout<<"MODULAR_DETERMINANT_BEGIN "<<n<<" prime "<<prime<<" coefficients "<<count<<std::endl;
 nmod_poly_t det;nmod_poly_init(det,prime);nmod_poly_mat_det_interpolate(det,A);if(nmod_poly_is_zero(det))return 8;
 nmod_mat_t value;nmod_mat_init(value,n,n,prime);
 for(ulong x:{3UL,5UL}){for(long i=0;i<n;i++)for(long j=0;j<n;j++)nmod_mat_entry(value,i,j)=nmod_poly_evaluate_nmod(nmod_poly_mat_entry(A,i,j),x);if(nmod_mat_det(value)!=nmod_poly_evaluate_nmod(det,x))return 9;}
 std::ofstream out(argv[2]);out<<det->length;for(long e=0;e<det->length;e++)out<<" "<<nmod_poly_get_coeff_ui(det,e);out<<"\n";out.close();if(!out)return 10;
 std::cout<<"MODULAR_DETERMINANT_EXACT_FP_ONLY degree "<<nmod_poly_degree(det)<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
 nmod_mat_clear(value);nmod_poly_clear(det);nmod_poly_mat_clear(A);fmpz_clear(tmp);return 0;
}
