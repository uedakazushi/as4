from pathlib import Path
import json,itertools,functools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def fixed_sources(ROOT,point,ctx,V):
 d=json.load(open(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));zero=ctx.constant(0);one=ctx.constant(1)
 def scalar(z):return sum((c*point[0]**int(m[0])*point[1]**int(m[1])*point[2]**int(m[2])for m,c in fmpq_mpoly(z,pc).to_dict().items()),fmpq(0))
 C=[[zero]*12 for _ in range(12)]
 for row,(i,j)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((scalar(z)*V[k]for k,z in enumerate(row)if z!='0'),zero);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[ctx.constant(c)for c in point];Q=[fmpq_mpoly(z,src).compose(*sub)for z in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];L=[sum((scalar(z)*V[k]for k,z in enumerate(row)),zero)for row in d['linear_rows']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8))
 def source(key):
  if key<1170:
   qi,mi=divmod(key,78);i,j=pairs[mi];return Q[qi]*V[i]*V[j]
  if key<1665:return pf(pfsets[key-1170])
  return pf(tuple(range(6)))*L[key-1665]
 return {'C':C,'P':pf(tuple(range(6))),'Q':Q,'L':L,'pf':pf,'source':source}
