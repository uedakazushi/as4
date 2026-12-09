// New finite integer determinant timing/input probe,not RF membership.
// At most eight prescribed points,120s/2GiB,304-square,2m coefficients.
#include <vector>
#include <fstream>
#include <flint/fmpz_poly_mat.h>
#include <flint/fmpz_mat.h>
#include <cstdio>
#include <iostream>
#include <string>
#include <chrono>
#include <unistd.h>
#include <sys/resource.h>
int main(int argc,char**argv){
 if(argc!=4)return 2;alarm(120);struct rlimit lim={2ULL<<30,2ULL<<30};if(setrlimit(RLIMIT_AS,&lim))return 3;
 std::ifstream pf(argv[2]);size_t count;pf>>count;if(!pf||count<1||count>8)return 10;std::vector<long>points(count);for(auto&v:points){pf>>v;if(!pf||v<1||v>100000)return 11;}
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};FILE*in=fopen(argv[1],"r");long n;if(!in||fscanf(in,"%ld",&n)!=1||n!=304)return 4;
 fmpz_poly_mat_t A;fmpz_poly_mat_init(A,n,n);long terms=0;
 for(long i=0;i<n;i++)for(long j=0;j<n;j++){auto*p=fmpz_poly_mat_entry(A,i,j);if(!fmpz_poly_fread(in,p)||fmpz_poly_degree(p)>100)return 5;terms+=p->length;if(terms>2000000)return 6;}fclose(in);
 fmpz_mat_t M;fmpz_mat_init(M,n,n);fmpz_t x,g,prod,det;fmpz_init(x);fmpz_init(g);fmpz_init(prod);fmpz_init(det);
 FILE*out=fopen(argv[3],"w");if(!out)return 9;
 for(long value:points){
  if(seconds()>120)return 7;fmpz_set_si(x,value);fmpz_one(prod);
  for(long i=0;i<n;i++)for(long j=0;j<n;j++)fmpz_poly_evaluate_fmpz(fmpz_mat_entry(M,i,j),fmpz_poly_mat_entry(A,i,j),x);
  for(long j=0;j<n;j++){fmpz_zero(g);for(long i=0;i<n;i++)fmpz_gcd(g,g,fmpz_mat_entry(M,i,j));if(fmpz_is_zero(g))fmpz_one(g);fmpz_mul(prod,prod,g);for(long i=0;i<n;i++)fmpz_divexact(fmpz_mat_entry(M,i,j),fmpz_mat_entry(M,i,j),g);}
  std::cout<<"EXACT_INTEGER_DETERMINANT_BEGIN tau "<<value<<" seconds "<<seconds()<<std::endl;fmpz_mat_det(det,M);fmpz_mul(det,det,prod);if(fmpz_bits(det)>40000)return 8;
  fprintf(out,"%ld ",value);fmpz_fprint(out,det);fputc('\n',out);fflush(out);
  std::cout<<"EXACT_INTEGER_DETERMINANT_DONE tau "<<value<<" bits "<<fmpz_bits(det)<<" seconds "<<seconds()<<std::endl;
 }
 fclose(out);fmpz_clear(x);fmpz_clear(g);fmpz_clear(prod);fmpz_clear(det);fmpz_mat_clear(M);fmpz_poly_mat_clear(A);return 0;
}
