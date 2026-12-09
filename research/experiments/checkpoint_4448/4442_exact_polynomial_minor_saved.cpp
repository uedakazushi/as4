#include <flint/fmpz_poly_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <chrono>
#include <stdexcept>
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}
uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short input");return x;}
int main(int argc,char**argv){try{if(argc!=3)return 2;auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344B)throw std::runtime_error("bad magic");r32(f);slong n=r32(f);if(r32(f)!=0||n<1||n>250)throw std::runtime_error("bad matrix shape");fmpz_poly_mat_t A;fmpz_poly_mat_init(A,n,n);fmpz_t c,at,left,right;fmpz_init(c);fmpz_init(at);fmpz_init(left);fmpz_init(right);slong bound=0;
for(slong j=0;j<n;j++){r32(f);uint32_t nr=r32(f);slong degree=0;for(uint32_t k=0;k<nr;k++){uint64_t row=r64(f);if(row>=uint64_t(n))throw std::runtime_error("row out of range");uint32_t nt=r32(f);for(uint32_t z=0;z<nt;z++){slong e=r32(f);uint32_t ln=r32(f);std::string ss(ln,0);f.read(ss.data(),ln);if(!f||e>=256||fmpz_set_str(c,ss.c_str(),10))throw std::runtime_error("bad polynomial");fmpz_poly_set_coeff_fmpz(fmpz_poly_mat_entry(A,row,j),e,c);degree=std::max(degree,e);}}bound+=degree;}
fmpz_poly_t determinant;fmpz_poly_init(determinant);std::cout<<"EXACT_MINOR_READY "<<n<<" degree_bound "<<bound<<" seconds "<<sec()<<std::endl;fmpz_poly_mat_det_fflu(determinant,A);if(fmpz_poly_degree(determinant)>bound)throw std::runtime_error("determinant degree exceeds bound");std::cout<<"DETERMINANT_PROPOSAL "<<fmpz_poly_degree(determinant)<<" seconds "<<sec()<<std::endl;
std::ofstream proposal(std::string(argv[2])+".proposal.json");proposal<<"{\"status\":\"EXACT_FLINT_FFLU_DETERMINANT_INDEPENDENT_INTERPOLATION_PENDING\",\"order\":"<<n<<",\"degree_bound\":"<<bound<<",\"coefficients\":[";for(slong kk=0;kk<fmpz_poly_length(determinant);kk++){fmpz_poly_get_coeff_fmpz(c,determinant,kk);char*ss=fmpz_get_str(nullptr,10,c);proposal<<(kk?",":"")<<"\""<<ss<<"\"";flint_free(ss);}proposal<<"],\"seconds\":"<<sec()<<"}\n";proposal.close();
fmpz_mat_t B;fmpz_mat_init(B,n,n);for(slong k=0;k<=bound;k++){fmpz_set_si(at,k);for(slong i=0;i<n;i++)for(slong j=0;j<n;j++)fmpz_poly_evaluate_fmpz(fmpz_mat_entry(B,i,j),fmpz_poly_mat_entry(A,i,j),at);fmpz_mat_det(left,B);fmpz_poly_evaluate_fmpz(right,determinant,at);if(!fmpz_equal(left,right))throw std::runtime_error("integer determinant interpolation identity failed");if(k%50==0)std::cout<<"EXACT_INTEGER_DETERMINANT_CHECK "<<k<<" of "<<bound+1<<" seconds "<<sec()<<std::endl;}
std::ofstream out(argv[2]);out<<"{\"status\":\"PASS_EXACT_POLYNOMIAL_DETERMINANT_DEGREE_BOUND_AND_INTEGER_INTERPOLATION\",\"order\":"<<n<<",\"degree_bound\":"<<bound<<",\"integer_determinants_verified\":"<<bound+1<<",\"coefficients\":[";for(slong k=0;k<fmpz_poly_length(determinant);k++){fmpz_poly_get_coeff_fmpz(c,determinant,k);char*ss=fmpz_get_str(nullptr,10,c);out<<(k?",":"")<<"\""<<ss<<"\"";flint_free(ss);}out<<"],\"seconds\":"<<sec()<<"}\n";std::cout<<"PASS_ALL_EXACT_INTEGER_INTERPOLATION_POINTS "<<bound+1<<" seconds "<<sec()<<std::endl;fmpz_mat_clear(B);fmpz_poly_clear(determinant);fmpz_poly_mat_clear(A);fmpz_clear(c);fmpz_clear(at);fmpz_clear(left);fmpz_clear(right);return 0;}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
