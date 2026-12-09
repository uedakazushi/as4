#include <flint/fmpz_poly.h>
// All serialized polynomials depend only on k = original tau.
// Sparse term numbering is preserved for exact old/new binary comparisons.
static slong up_terms(const fmpz_poly_t p){slong n=0;for(slong i=0;i<fmpz_poly_length(p);i++)if(!fmpz_is_zero(p->coeffs+i))n++;return n;}
static slong up_exponent(const fmpz_poly_t p,slong at){for(slong i=fmpz_poly_degree(p);i>=0;i--)if(!fmpz_is_zero(p->coeffs+i)){if(!at)return i;at--;}throw std::runtime_error("invalid sparse term index");}
static void up_exp(ulong*e,const fmpz_poly_t p,slong at){e[0]=up_exponent(p,at);e[1]=e[2]=0;}
static void up_term_coeff(fmpz_t c,const fmpz_poly_t p,slong at){fmpz_poly_get_coeff_fmpz(c,p,up_exponent(p,at));}
static slong up_degree(const fmpz_poly_t p,int variable){return fmpz_poly_is_zero(p)?-1:variable==0?fmpz_poly_degree(p):0;}
static void up_get_coeff(fmpz_t c,const fmpz_poly_t p,const ulong*e){if(e[1]||e[2]){fmpz_zero(c);return;}fmpz_poly_get_coeff_fmpz(c,p,e[0]);}
static void up_set_coeff(fmpz_poly_t p,const fmpz_t c,const ulong*e){if(e[1]||e[2])throw std::runtime_error("univariate backend rejects an active second parameter");fmpz_poly_set_coeff_fmpz(p,e[0],c);}
static int up_pretty(fmpz_poly_t p,const char*s){
 std::string t(s);fmpz_poly_zero(p);
 if(t=="k"){fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="k-2"){fmpz_poly_set_coeff_si(p,0,-2);fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="k-4"){fmpz_poly_set_coeff_si(p,0,-4);fmpz_poly_set_coeff_si(p,1,1);}
 else if(t=="2*k-9"){fmpz_poly_set_coeff_si(p,0,-9);fmpz_poly_set_coeff_si(p,1,2);}
 else throw std::runtime_error("unexpected explicit unit factor in univariate backend");
 return 0;
}
#define fmpz_mpoly_init(p,c) fmpz_poly_init(p)
#define fmpz_mpoly_clear(p,c) fmpz_poly_clear(p)
#define fmpz_mpoly_set(p,q,c) fmpz_poly_set(p,q)
#define fmpz_mpoly_swap(p,q,c) fmpz_poly_swap(p,q)
#define fmpz_mpoly_is_zero(p,c) fmpz_poly_is_zero(p)
#define fmpz_mpoly_is_one(p,c) fmpz_poly_is_one(p)
#define fmpz_mpoly_is_fmpz(p,c) (fmpz_poly_degree(p)<=0)
#define fmpz_mpoly_one(p,c) fmpz_poly_one(p)
#define fmpz_mpoly_mul(p,a,b,c) fmpz_poly_mul(p,a,b)
#define fmpz_mpoly_gcd(p,a,b,c) (fmpz_poly_gcd(p,a,b),1)
#define fmpz_mpoly_divides(p,a,b,c) fmpz_poly_divides(p,a,b)
#define fmpz_mpoly_neg(p,a,c) fmpz_poly_neg(p,a)
#define fmpz_mpoly_sub(p,a,b,c) fmpz_poly_sub(p,a,b)
#define fmpz_mpoly_primitive_part(p,a,c) fmpz_poly_primitive_part(p,a)
#define fmpz_mpoly_length(p,c) up_terms(p)
#define fmpz_mpoly_degree_si(p,v,c) up_degree(p,v)
#define fmpz_mpoly_total_degree_si(p,c) fmpz_poly_degree(p)
#define fmpz_mpoly_get_term_exp_ui(e,p,i,c) up_exp(e,p,i)
#define fmpz_mpoly_get_term_coeff_fmpz(z,p,i,c) up_term_coeff(z,p,i)
#define fmpz_mpoly_get_coeff_fmpz_ui(z,p,e,c) up_get_coeff(z,p,e)
#define fmpz_mpoly_set_coeff_fmpz_ui(p,z,e,c) up_set_coeff(p,z,e)
#define fmpz_mpoly_get_str_pretty(p,n,c) fmpz_poly_get_str_pretty(p,(n)[0])
#define fmpz_mpoly_set_str_pretty(p,s,n,c) up_pretty(p,s)
