#include <cstdio>
#include <cstdlib>
#include <unistd.h>
#include <sys/resource.h>
#include <flint/fmpz_poly_mat.h>

// New graded-linear method. It does not enlarge the old40-square solver:
// at most40 independent rows and300 columns,120s,2GiB per process.
int main(int argc,char**argv){
    if(argc!=3)return 2;
    alarm(120);
    struct rlimit lim={2ULL*1024*1024*1024,2ULL*1024*1024*1024};
    if(setrlimit(RLIMIT_AS,&lim))return 3;
    FILE*in=fopen(argv[1],"r");if(!in)return 4;
    long nr,nc;if(fscanf(in,"%ld%ld",&nr,&nc)!=2||nr<1||nr>40||nc<nr||nc>300)return 5;
    fmpz_poly_mat_t A,R;fmpz_poly_t den;
    fmpz_poly_mat_init(A,nr,nc);fmpz_poly_mat_init(R,nr,nc);fmpz_poly_init(den);
    long total=0;
    for(long i=0;i<nr;i++)for(long j=0;j<nc;j++){
        fmpz_poly_struct*p=fmpz_poly_mat_entry(A,i,j);
        if(!fmpz_poly_fread(in,p)||fmpz_poly_degree(p)>1024)return 6;
        total+=p->length;if(total>2000000)return 7;
        for(long h=0;h<p->length;h++)if(fmpz_bits(p->coeffs+h)>40000)return 8;
    }
    fclose(in);
    long rank=fmpz_poly_mat_rref(R,den,A);
    if(rank!=nr||fmpz_poly_is_zero(den))return 9;
    total=0;
    for(long i=0;i<nr;i++)for(long j=0;j<nc;j++){
        fmpz_poly_struct*p=fmpz_poly_mat_entry(R,i,j);
        total+=p->length;if(total>4000000||fmpz_poly_degree(p)>24000)return 10;
        for(long h=0;h<p->length;h++)if(fmpz_bits(p->coeffs+h)>40000)return 11;
    }
    FILE*out=fopen(argv[2],"w");if(!out)return 12;
    fprintf(out,"%ld %ld %ld\n",nr,nc,rank);fmpz_poly_fprint(out,den);fputc('\n',out);
    for(long i=0;i<nr;i++)for(long j=0;j<nc;j++){
        fmpz_poly_fprint(out,fmpz_poly_mat_entry(R,i,j));fputc('\n',out);
    }
    fclose(out);fmpz_poly_clear(den);fmpz_poly_mat_clear(A);fmpz_poly_mat_clear(R);
    return 0;
}
