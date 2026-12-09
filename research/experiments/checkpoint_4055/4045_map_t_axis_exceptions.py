from pathlib import Path
import json,sympy as s,time
st=time.monotonic();d=json.load(open('work/4042_t_axis_filtration_norm_inventory.json'));n,u=s.symbols('n u');mapped={};details=[]
for ix,cs in enumerate(d['irreducible_factors'].values()):
 f=sum(s.Rational(c)*n**j for j,c in enumerate(cs));res=s.resultant(f,u*n*n-(n*n+1)**2,n)
 if not res:raise AssertionError('zero resultant')
 tags=[]
 for q,ex in s.factor_list(res,u)[1]:
  if not s.Poly(q,u).degree():continue
  q=s.Poly(q,u).monic().as_expr();key=str(q);mapped[key]=[str(c)for c in reversed(s.Poly(q,u).all_coeffs())];tags.append(key)
 details.append({'n_factor_index':ix,'n_degree':len(cs)-1,'u_factors':tags});print('NORM_FACTOR_MAP',ix,len(cs)-1,tags,flush=True)
rep={'status':'EXACT_RESULTANT_EXCLUSION_MAP_NOT_CLASSIFICATION','u_factors':mapped,'details':details,'seconds':time.monotonic()-st};Path('work/4045_t_axis_exceptions_u.json').write_text(json.dumps(rep,indent=2)+'\n');print('U_FACTOR_COUNT',len(mapped),'seconds',time.monotonic()-st)
