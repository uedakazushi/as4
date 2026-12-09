#include <stdio.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
int main(void) {
 long n,k; if(scanf("%ld %ld",&n,&k)!=2)return 2;
 fmpz_poly_mat_t A,B,X,Y,Z; fmpz_poly_t den,g,tmp;
 fmpz_poly_mat_init(A,n,n); fmpz_poly_mat_init(B,n,k); fmpz_poly_mat_init(X,n,k); fmpz_poly_mat_init(Y,n,k); fmpz_poly_mat_init(Z,n,k);
 fmpz_poly_init(den); fmpz_poly_init(g); fmpz_poly_init(tmp);
 for(long i=0;i<n;i++)for(long j=0;j<n;j++)if(!fmpz_poly_fread(stdin,fmpz_poly_mat_entry(A,i,j)))return 3;
 for(long i=0;i<n;i++)for(long j=0;j<k;j++)if(!fmpz_poly_fread(stdin,fmpz_poly_mat_entry(B,i,j)))return 4;
 fprintf(stderr,"solve %ld x %ld with %ld right sides\n",n,n,k);fflush(stderr);
 int ok=fmpz_poly_mat_solve(X,den,A,B);if(!ok){fprintf(stderr,"singular\n");return 5;}
 fprintf(stderr,"solve done, denominator degree %ld\n",fmpz_poly_degree(den));fflush(stderr);
 fmpz_poly_mat_mul(Y,A,X);fmpz_poly_mat_scalar_mul_fmpz_poly(Z,B,den);if(!fmpz_poly_mat_equal(Y,Z))return 6;
 fmpz_poly_set(g,den);
 for(long i=0;i<n;i++)for(long j=0;j<k;j++)fmpz_poly_gcd(g,g,fmpz_poly_mat_entry(X,i,j));
 fprintf(stderr,"common gcd degree %ld\n",fmpz_poly_degree(g));fflush(stderr);
 fmpz_poly_div(den,den,g);fmpz_poly_fprint(stdout,den);putchar('\n');
 for(long i=0;i<n;i++)for(long j=0;j<k;j++){fmpz_poly_div(tmp,fmpz_poly_mat_entry(X,i,j),g);fmpz_poly_fprint(stdout,tmp);putchar('\n');}
 return 0;
}
