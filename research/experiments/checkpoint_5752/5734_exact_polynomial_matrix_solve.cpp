#include <flint/fmpz.h>
#include <flint/flint.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
#include <iostream>
#include <fstream>
#include <string>
#include <chrono>
using namespace std;
void emit(ostream&out,const fmpz_poly_t p){slong n=fmpz_poly_length(p);out<<n;for(slong k=0;k<n;k++){char*s=fmpz_get_str(nullptr,10,fmpz_poly_get_coeff_ptr(p,k));out<<" "<<s;flint_free(s);}out<<"\n";}
int main(int argc,char**argv){auto st=chrono::steady_clock::now();ifstream in(argv[1]);slong n,m,e;in>>n>>m>>e;fmpz_poly_mat_t A,B,X;fmpz_poly_mat_init(A,n,n);fmpz_poly_mat_init(B,n,m);fmpz_poly_mat_init(X,n,m);fmpz_t v;fmpz_init(v);for(slong l=0;l<e;l++){slong i,j,k;in>>i>>j>>k;auto p=(j<n)?fmpz_poly_mat_entry(A,i,j):fmpz_poly_mat_entry(B,i,j-n);for(slong z=0;z<k;z++){string s;in>>s;fmpz_set_str(v,s.c_str(),10);fmpz_poly_set_coeff_fmpz(p,z,v);}}fmpz_poly_t den,g,h,tmp;fmpz_poly_init(den);fmpz_poly_init(g);fmpz_poly_init(h);fmpz_poly_init(tmp);cerr<<"READ_MATRIX "<<n<<" "<<m<<endl;int ok=fmpz_poly_mat_solve_fflu(X,den,A,B);cerr<<"SOLVE_RETURN "<<ok<<" denominator_degree "<<fmpz_poly_degree(den)<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<endl;if(!ok)return 2;fmpz_poly_set(g,den);for(slong i=0;i<n;i++)for(slong j=0;j<m;j++){fmpz_poly_gcd(h,g,fmpz_poly_mat_entry(X,i,j));fmpz_poly_swap(g,h);}cerr<<"GLOBAL_GCD_DEGREE "<<fmpz_poly_degree(g)<<endl;fmpz_poly_divexact(tmp,den,g);fmpz_poly_swap(tmp,den);ofstream out(argv[2]);out<<n<<" "<<m<<"\n";emit(out,den);for(slong i=0;i<n;i++)for(slong j=0;j<m;j++){fmpz_poly_divexact(tmp,fmpz_poly_mat_entry(X,i,j),g);emit(out,tmp);}cerr<<"DONE elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<endl;return 0;}
