// Bounded finite-field univariate discovery. No characteristic-zero claim.
#include <flint/nmod_poly_mat.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
int main(int argc,char**argv){try{
 require(argc==2,"usage: solver DIRECTORY");std::string dir=argv[1];
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 size_t n,m,nnz;ulong p;std::ifstream in(dir+"/input.txt");in>>n>>m>>p>>nnz;
 require(bool(in)&&n>0&&n<=33&&m>0&&m<=2&&p<2000000000&&nnz<=1000000,"finite univariate matrix gates");
 nmod_poly_mat_t A,B,X,AX,DB;nmod_poly_mat_init(A,n,n,p);nmod_poly_mat_init(B,n,m,p);nmod_poly_mat_init(X,n,m,p);nmod_poly_mat_init(AX,n,m,p);nmod_poly_mat_init(DB,n,m,p);
 nmod_poly_t den,g,num,rd;nmod_poly_init(den,p);nmod_poly_init(g,p);nmod_poly_init(num,p);nmod_poly_init(rd,p);
 for(size_t z=0;z<nnz;++z){size_t i,j,a;ulong c;in>>i>>j>>a>>c;require(bool(in)&&i<n&&j<n+m&&a<=128&&c<p,"univariate input degree128 gate");auto e=j<n?nmod_poly_mat_entry(A,i,j):nmod_poly_mat_entry(B,i,j-n);require(nmod_poly_get_coeff_ui(e,a)==0,"duplicate input term");nmod_poly_set_coeff_ui(e,a,c);}
 require(nmod_poly_mat_solve(X,den,A,B),"singular univariate discovery matrix");
 require(seconds()<120,"120-second univariate solve gate");
 nmod_poly_mat_mul(AX,A,X);nmod_poly_mat_scalar_mul_nmod_poly(DB,B,den);require(nmod_poly_mat_equal(AX,DB),"univariate source cross-product failed");
 std::ofstream out(dir+"/solution.txt");
 for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j){auto v=nmod_poly_mat_entry(X,i,j);nmod_poly_gcd(g,v,den);nmod_poly_div(num,v,g);nmod_poly_div(rd,den,g);
  require(nmod_poly_degree(num)<=5000&&nmod_poly_degree(rd)<=5000,"univariate output degree5000 gate");
  out<<i<<' '<<j;for(auto poly:{num,rd}){out<<' '<<nmod_poly_length(poly);for(slong a=0;a<nmod_poly_length(poly);++a)out<<' '<<nmod_poly_get_coeff_ui(poly,a);}out<<'\n';
 }
 std::cout<<"FINITE_FIELD_UNIVARIATE_DISCOVERY_ONLY seconds "<<seconds()<<" raw_denominator_degree "<<nmod_poly_degree(den)<<std::endl;
 nmod_poly_clear(den);nmod_poly_clear(g);nmod_poly_clear(num);nmod_poly_clear(rd);nmod_poly_mat_clear(A);nmod_poly_mat_clear(B);nmod_poly_mat_clear(X);nmod_poly_mat_clear(AX);nmod_poly_mat_clear(DB);return 0;
 }catch(const std::exception&e){std::cerr<<"NO_UNIVARIATE_SOLUTION: "<<e.what()<<std::endl;return 1;}}
