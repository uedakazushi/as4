from pathlib import Path
import json,sympy as S
n=S.Symbol('n');slug='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_t_zero_generic_complete';c=json.load(open('certificates/'+slug+'_certificate.json'));out=[]
for rec in c['restricted_old_literal_denominators']:
 p=S.Poly.from_list(list(reversed(rec['coefficients'])),n);co,fs=S.factor_list(p.as_expr());out.append({'target_key':rec['target_key'],'coefficient':str(co),'factors':[{'polynomial':str(f),'degree':S.degree(f,n),'multiplicity':m,'coefficients':[str(v) for v in reversed(S.Poly(f,n).all_coeffs())]} for f,m in fs]})
r={'status':'EXACT_RESTRICTED_DENOMINATOR_FACTORIZATION_NOT_NECESSITY_PROOF_AT_ROOTS','records':out};Path('work/4561_diagonal_necessity_bad_inventory.json').write_text(json.dumps(r,indent=2,default=int)+'\n');print(json.dumps(r,indent=2,default=int))
