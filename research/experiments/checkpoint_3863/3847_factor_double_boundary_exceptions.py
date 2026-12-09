from pathlib import Path
import json,time
from flint import fmpz_poly,fmpq_poly
st=time.monotonic();path=Path('work/3846_double_boundary_QQ_generic_generic_factors.txt');factors={};count=0
for line in path.read_text().splitlines():
 v=list(map(int,line.split()));assert v[0]==len(v)-1;p=fmpz_poly(v[1:]);assert p;count+=1;u,ff=p.factor()
 for q,e in ff:
  if q.degree()<1:continue
  qq=fmpq_poly(q);qq=qq/qq[qq.degree()];key=tuple(str(c)for c in qq.coeffs());factors[key]=qq
D=fmpq_poly([1])
for q in factors.values():D*=q
D=D/D[D.degree()];assert D.gcd(D.derivative())==fmpq_poly([1]);report={'status':'EXACT_FIELD_ELIMINATION_EXCEPTION_POLYNOMIAL_NOT_YET_CLOSED_CLASSIFICATION','recorded_division_factors':count,'distinct_irreducible_factors':len(factors),'squarefree_degree':D.degree(),'factors':[[str(c)for c in q.coeffs()]for q in factors.values()],'factor_degrees':sorted(q.degree()for q in factors.values()),'seconds':time.monotonic()-st};Path('work/3847_double_boundary_exception_factors.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
