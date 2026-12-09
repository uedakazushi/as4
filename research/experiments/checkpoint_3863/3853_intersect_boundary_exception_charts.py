from pathlib import Path
from flint import fmpz_poly,fmpq_poly,fmpq
import json,time
st=time.monotonic();one=json.loads(Path('work/3847_double_boundary_exception_factors.json').read_text());A={tuple(v)for v in one['factors']};B=set();seen=set()
for line in Path('work/3848_double_boundary_reverse_QQ_generic_factors.txt').read_text().splitlines():
 vals=list(map(int,line.split()));assert vals[0]==len(vals)-1;q=fmpq_poly(vals[1:]);q=q/q[q.degree()];key=tuple(str(c)for c in q.coeffs())
 if key in seen:continue
 seen.add(key)
 for p,e in fmpz_poly(vals[1:]).factor()[1]:
  pp=fmpq_poly(p);pp=pp/pp[pp.degree()];B.add(tuple(str(c)for c in pp.coeffs()))
common=A&B;D=fmpq_poly([1])
for v in common:D*=fmpq_poly([fmpq(c)for c in v])
report={'status':'EXACT_QQ_TWO_ELIMINATION_CHART_UNION_EXCEPTION_FACTOR_INTERSECTION','first_irreducible_count':len(A),'second_irreducible_count':len(B),'common_count':len(common),'common_squarefree_degree':D.degree(),'common_factors':sorted([list(v)for v in common],key=len),'seconds':time.monotonic()-st};Path('work/3853_double_boundary_common_exceptions.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
