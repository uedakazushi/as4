#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
static double elapsed(struct timespec a){struct timespec b;clock_gettime(CLOCK_MONOTONIC,&b);return (b.tv_sec-a.tv_sec)+1e-9*(b.tv_nsec-a.tv_nsec);}
static void read_poly(FILE *in,fmpz_poly_t p){if(fmpz_poly_fread(in,p)<=0){fprintf(stderr,"Polynomial input parse failure\n");exit(2);}}
int main(int argc,char **argv){
 setvbuf(stdout,NULL,_IONBF,0);if(argc!=3){fprintf(stderr,"usage: solver input output\n");return 2;}struct timespec started;clock_gettime(CLOCK_MONOTONIC,&started);FILE *in=fopen(argv[1],"r");if(!in)return 2;long mm,nn,kk;if(fscanf(in,"%ld %ld %ld",&mm,&nn,&kk)!=3||nn<=0||mm<nn||kk<=0||nn>2048||mm>8192||kk>64)return 2;slong m=mm,n=nn,k=kk;slong *rr=flint_malloc(n*sizeof(slong));
 for(slong i=0;i<n;i++){long v;if(fscanf(in,"%ld",&v)!=1||v<0||v>=m)return 2;rr[i]=v;for(slong j=0;j<i;j++)if(rr[j]==v)return 2;}
 fmpz_poly_mat_t M,T,A,B,X,check,expected;fmpz_poly_mat_init(M,m,n);fmpz_poly_mat_init(T,m,k);fmpz_poly_mat_init(A,n,n);fmpz_poly_mat_init(B,n,k);fmpz_poly_mat_init(X,n,k);fmpz_poly_mat_init(check,m,k);fmpz_poly_mat_init(expected,m,k);
 for(slong i=0;i<m;i++)for(slong j=0;j<n;j++)read_poly(in,fmpz_poly_mat_entry(M,i,j));for(slong i=0;i<m;i++)for(slong j=0;j<k;j++)read_poly(in,fmpz_poly_mat_entry(T,i,j));fclose(in);
 for(slong i=0;i<n;i++){for(slong j=0;j<n;j++)fmpz_poly_set(fmpz_poly_mat_entry(A,i,j),fmpz_poly_mat_entry(M,rr[i],j));for(slong j=0;j<k;j++)fmpz_poly_set(fmpz_poly_mat_entry(B,i,j),fmpz_poly_mat_entry(T,rr[i],j));}
 printf("FLINT_HEADER %s RUNTIME %s\n",FLINT_VERSION,flint_version);printf("INTEGER_POLYNOMIAL_MATRIX_READY %ld %ld %ld ELAPSED %.3f\n",mm,nn,kk,elapsed(started));fmpz_poly_t den;fmpz_poly_init(den);
 if(!fmpz_poly_mat_solve(X,den,A,B)||fmpz_poly_is_zero(den)){fprintf(stderr,"Square polynomial matrix singular or solver failed\n");return 3;}printf("EXACT_POLYNOMIAL_MATRIX_SOLVED DEN_DEGREE %ld ELAPSED %.3f\n",(long)fmpz_poly_degree(den),elapsed(started));
 fmpz_poly_mat_mul(check,M,X);fmpz_poly_mat_scalar_mul_fmpz_poly(expected,T,den);if(!fmpz_poly_mat_equal(check,expected)){fprintf(stderr,"FULL_RECTANGULAR_POLYNOMIAL_IDENTITY_FAIL\n");return 4;}printf("FULL_RECTANGULAR_POLYNOMIAL_IDENTITY_PASS ELAPSED %.3f\n",elapsed(started));
 FILE *out=fopen(argv[2],"w");if(!out)return 2;fprintf(out,"%ld %ld\n",nn,kk);fmpz_poly_t g,dsmall,tmp;fmpz_poly_init(g);fmpz_poly_init(dsmall);fmpz_poly_init(tmp);
 for(slong j=0;j<k;j++){
  fmpz_poly_set(g,den);for(slong i=0;i<n;i++){if(!fmpz_poly_is_zero(fmpz_poly_mat_entry(X,i,j)))fmpz_poly_gcd(g,g,fmpz_poly_mat_entry(X,i,j));if(fmpz_poly_is_one(g))break;}
  fmpz_poly_divexact(dsmall,den,g);fmpz_poly_fprint(out,dsmall);fputc('\n',out);for(slong i=0;i<n;i++){fmpz_poly_divexact(tmp,fmpz_poly_mat_entry(X,i,j),g);fmpz_poly_fprint(out,tmp);fputc('\n',out);}printf("RHS_COMMON_FACTOR_REMOVED %ld DEN_DEGREE %ld ELAPSED %.3f\n",(long)j,(long)fmpz_poly_degree(dsmall),elapsed(started));
 }
 fclose(out);fmpz_poly_clear(g);fmpz_poly_clear(dsmall);fmpz_poly_clear(tmp);fmpz_poly_clear(den);fmpz_poly_mat_clear(M);fmpz_poly_mat_clear(T);fmpz_poly_mat_clear(A);fmpz_poly_mat_clear(B);fmpz_poly_mat_clear(X);fmpz_poly_mat_clear(check);fmpz_poly_mat_clear(expected);flint_free(rr);flint_cleanup();printf("EXACT_UNIVARIATE_POLYNOMIAL_SOLVER_PASS ELAPSED %.3f\n",elapsed(started));return 0;
}
