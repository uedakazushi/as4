from pathlib import Path
s=Path('work/5265_localized_univariate_constant_priority.cpp').read_text().replace('#include <flint/fmpz_mpoly.h>','#include <flint/fmpz_poly.h>')
s=s.replace('static fmpz_mpoly_ctx_t CTX;','')
s=s.replace('fmpz_mpoly','fmpz_poly').replace(',CTX','').replace('(p,CTX)','(p)')
s=s.replace('fmpz_poly_total_degree_si','fmpz_poly_degree')
s=s.replace('Pol c;if(!fmpz_poly_gcd(c.p,a.p,b.p))throw std::runtime_error("gcd failed");return c;','Pol c;fmpz_poly_gcd(c.p,a.p,b.p);return c;')
start=s.index('fmpz_poly_ctx_init');end=s.index('fmpz_t tmp;',start)
s=s[:start]+'''allowed_D=std::make_unique<Pol>();fmpz_poly_set_coeff_si(allowed_D->p,1,1);fmpz_poly_set_coeff_si(allowed_D->p,2,-2);fmpz_poly_set_coeff_si(allowed_D->p,3,-1);fmpz_poly_set_coeff_si(allowed_D->p,4,2);'''+s[end:]
s=s.replace('ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_poly_set_coeff_fmpz_ui(a.p,tmp,exp);','fmpz_poly_set_coeff_fmpz(a.p,m&255,tmp);')
start=s.index('slong n=fmpz_poly_length(a.p);w32(n);');end=s.index('fmpz_poly_get_term_coeff_fmpz(tmp,a.p,k);',start)+len('fmpz_poly_get_term_coeff_fmpz(tmp,a.p,k);')
s=s[:start]+'''slong n=0;for(slong k=0;k<fmpz_poly_length(a.p);k++)if(!fmpz_is_zero(fmpz_poly_get_coeff_ptr(a.p,k)))n++;w32(n);for(slong k=0;k<fmpz_poly_length(a.p);k++){fmpz_poly_get_coeff_fmpz(tmp,a.p,k);if(fmpz_is_zero(tmp))continue;if(k>=256)throw std::runtime_error("exponent overflow");w32(k);'''+s[end:]
s=s.replace('EXACT_LOCALIZED_QQ_UNIVARIATE','EXACT_LOCALIZED_QQ_ZZPOLY_UNIVARIATE')
Path('work/5267_ZZpoly_localized_univariate.cpp').write_text(s)
