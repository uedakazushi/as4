import sys
sys.path.insert(0,'code')
"""Exact original-candidate exclusion on a finite open triple-cubic curve.

The large witness is checked by every original polynomial coefficient.
Rational interpolation and modular reconstruction are proposal mechanisms;
neither is used as a proof step by this verifier.
"""
from pathlib import Path
import json,time,itertools,functools,math
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_triple_cubic_t3_exclusion import fresh_triple_curve_cyclic_kernel

def build_double_cubic_sample_model(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));V=ctx.gens()[:12];t=ctx.gens()[12];z=ctx.constant(0);o=ctx.constant(1);images=list(V)+[ctx.constant(fmpq(5)),ctx.constant(fmpq(17,4)),t]
 def poly(s):return fmpq_mpoly(s,old).compose(*images)
 N=[[poly(c)for c in row]for row in family['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
 for row,(i,j)in enumerate(itertools.combinations(range(12),2)):C[i][j]=sum((N[row][k]*V[k]for k in range(12)),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 Q=[poly(s)for s in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];P=pf(tuple(range(6)));sources=[q*V[i]*V[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];assert len(sources)==1665
 weights=[0,1,0,1,1,0,1,0,1,0,0,1];tc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('tau',));removed=[]
 def descend(q):
  items=[(ex[:12],int(ex[12])+sum(weights[j]*int(ex[j])for j in range(12)),co)for ex,co in q.to_dict().items()]
  if not items:removed.append(0);return tc.constant(0)
  assert len({k%2 for ex,k,co in items})==1;low=min(k for ex,k,co in items);removed.append(low);dd={}
  for ex,k,co in items:dd[ex+((k-low)//2,)]=dd.get(ex+((k-low)//2,),0)+co
  return tc.from_dict(dd)
 normalized_sources=[descend(q)for q in sources];normalized_P=descend(P);normalized_Q=[descend(q)for q in Q]
 for j in range(12):assert descend(P*V[j])==normalized_P*tc.gen(j)
 return locals()

if __name__=="__main__":
 m=build_double_cubic_sample_model(".");print("FRESH_DOUBLE_ROOT_X5_Y17over4_TAU_MODEL",len(m["normalized_sources"]))
