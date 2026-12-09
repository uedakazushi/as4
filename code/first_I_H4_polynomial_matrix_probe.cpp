// Bounded one-prime polynomial matrix discovery; not a characteristic-zero proof.
#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <cassert>
#include <chrono>
int main(int argc,char**argv){
 assert(argc==4);auto start=std::chrono::steady_clock::now();std::ifstream in(argv[1]);slong nr,n,ne;in>>nr>>n>>ne;assert(nr==210&&n==177&&ne<=40000);ulong p=std::stoul(argv[3]);assert(p<2147483648UL);std::vector<slong>rows(n),index(nr,-1);for(slong i=0;i<n;i++){in>>rows[i];assert(rows[i]>=0&&rows[i]<nr&&index[rows[i]]<0);index[rows[i]]=i;}
 nmod_poly_mat_t full,A,B,X;nmod_poly_mat_init(full,nr,n+1,p);nmod_poly_mat_init(A,n,n,p);nmod_poly_mat_init(B,n,1,p);nmod_poly_mat_init(X,n,1,p);fmpz_t z;fmpz_init(z);
 for(slong h=0;h<ne;h++){slong i,j,nnz;in>>i>>j>>nnz;assert(i>=0&&i<nr&&j>=0&&j<=n&&nnz<=65);for(slong b=0;b<nnz;b++){slong a;std::string c;in>>a>>c;assert(a>=0&&a<=64);assert(!fmpz_set_str(z,c.c_str(),10)&&fmpz_bits(z)<=512);nmod_poly_set_coeff_ui(nmod_poly_mat_entry(full,i,j),a,fmpz_fdiv_ui(z,p));}}
 for(slong i=0;i<n;i++){for(slong j=0;j<n;j++)nmod_poly_set(nmod_poly_mat_entry(A,i,j),nmod_poly_mat_entry(full,rows[i],j));nmod_poly_set(nmod_poly_mat_entry(B,i,0),nmod_poly_mat_entry(full,rows[i],n));}
 nmod_poly_t den,g,q,tmp,res;nmod_poly_init(den,p);nmod_poly_init(g,p);nmod_poly_init(q,p);nmod_poly_init(tmp,p);nmod_poly_init(res,p);std::cout<<"BEGIN_BOUNDED_H4_POLYNOMIAL_SOLVE_177 "<<p<<std::endl;
 int ok=nmod_poly_mat_solve(X,den,A,B);assert(ok&&!nmod_poly_is_zero(den));nmod_poly_set(g,den);for(slong j=0;j<n;j++)nmod_poly_gcd(g,g,nmod_poly_mat_entry(X,j,0));nmod_poly_divrem(q,res,den,g);assert(nmod_poly_is_zero(res));nmod_poly_set(den,q);for(slong j=0;j<n;j++){nmod_poly_divrem(q,res,nmod_poly_mat_entry(X,j,0),g);assert(nmod_poly_is_zero(res));nmod_poly_set(nmod_poly_mat_entry(X,j,0),q);}
 assert(nmod_poly_degree(den)<=4096);for(slong j=0;j<n;j++)assert(nmod_poly_degree(nmod_poly_mat_entry(X,j,0))<=4096);
 ulong lead=n_invmod(nmod_poly_get_coeff_ui(den,nmod_poly_degree(den)),p);nmod_poly_scalar_mul_nmod(den,den,lead);for(slong j=0;j<n;j++)nmod_poly_scalar_mul_nmod(nmod_poly_mat_entry(X,j,0),nmod_poly_mat_entry(X,j,0),lead);
 for(slong i=0;i<nr;i++){nmod_poly_zero(res);for(slong j=0;j<n;j++){nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,j),nmod_poly_mat_entry(X,j,0));nmod_poly_add(res,res,tmp);}nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,n),den);nmod_poly_sub(res,res,tmp);assert(nmod_poly_is_zero(res));}
 std::ofstream out(argv[2]);auto write=[&](nmod_poly_t f){slong len=nmod_poly_length(f);out<<len;for(slong a=0;a<len;a++)out<<' '<<nmod_poly_get_coeff_ui(f,a);out<<'\n';};write(den);for(slong j=0;j<n;j++)write(nmod_poly_mat_entry(X,j,0));double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();assert(seconds<300);std::cout<<"PASS_MODULAR_ALL210_POLYNOMIAL_ROWS den_degree "<<nmod_poly_degree(den)<<" seconds "<<seconds<<" DISCOVERY_ONLY"<<std::endl;
 nmod_poly_clear(den);nmod_poly_clear(g);nmod_poly_clear(q);nmod_poly_clear(tmp);nmod_poly_clear(res);fmpz_clear(z);nmod_poly_mat_clear(full);nmod_poly_mat_clear(A);nmod_poly_mat_clear(B);nmod_poly_mat_clear(X);flint_cleanup();
}
