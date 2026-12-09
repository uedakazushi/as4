from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
st=time.monotonic();p=Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json');D=json.loads(p.read_text());ctx=fmpq_mpoly_ctx.get(('h',),ordering='lex');factors={}
for j,z in enumerate(D['excluded_polynomials']):
 q=fmpq_mpoly(z,ctx);dc=q.to_dict();n=max(m[0]for m in dc);den=math.lcm(*[int(c.denominator)for c in dc.values()]);f=fmpz_poly([int(dc.get((k,),0)*den)for k in range(n+1)]);unit,ff=f.factor()
 for v,e in ff:
  if v[v.degree()]<0:v=-v
  factors[str(v)]=[int(c)for c in v.coeffs()]
 print('EXCLUSION_FACTOR',j,'DEG',n,'FACTORS',len(factors),'SEC',time.monotonic()-st,flush=True)
R={'status':'EXACT_FINITE_EXCLUSION_FACTOR_DEDUPLICATION','source_input_sha256':D['input_sha256'],'irreducible_factors':factors,'factor_count':len(factors),'total_distinct_degree':sum(len(v)-1 for v in factors.values()),'seconds':time.monotonic()-st};Path('work/3685_factored_axis_exclusions.json').write_text(json.dumps(R,indent=2)+'\n');print('DONE',R['factor_count'],R['total_distinct_degree'],R['seconds'],flush=True)
