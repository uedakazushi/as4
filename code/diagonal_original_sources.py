"""Fresh raw original first-I sources on the diagonal after the global three-linear split."""
from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def fresh_diagonal_sources(root, permutation=None):
 st=time.monotonic();family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());quad=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));n,*W=ctx.gens();zero=ctx.constant(0);pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def coefficient(s):return fmpq_mpoly(s,pc).compose(n,n,zero)
 free=[0,1,3,4,5,6,8,9,11];L=[[coefficient(s)for s in row]for row in family['linear_rows']];ell=[sum((row[k]*W[j]for j,k in enumerate(free)),zero)for row in L];V=[zero]*12
 for j,k in enumerate(free):V[k]=W[j]
 V[0]+=ell[0]/2;V[7]=-ell[0]/4;V[2]=-n*ell[0]/2-3*ell[1]/2;V[10]=-ell[2]
 assert all(not sum((a*b for a,b in zip(row,V)),zero)for row in L);assert V[0]+2*V[7]==W[0]
 C=[[zero]*12 for _ in range(12)]
 for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((coefficient(s)*V[k]for k,s in enumerate(row)if s!='0'),zero);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[fmpq_mpoly(s,qc).compose(*(V+[n,n,zero]))for s in quad['known_six_quadrics']+[v['quadric']for v in quad['records']]+[quad['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)))
 for degree,polys in [(2,Q),(3,[P]),(4,Pf)]:assert all(sum(ex[1:])==degree for p in polys for ex,c in p.to_dict().items())
 if permutation is not None:
  assert sorted(permutation)==list(range(9))
  sub=[n]+[W[j]for j in permutation]
  Q=[p.compose(*sub)for p in Q];Pf=[p.compose(*sub)for p in Pf];P=P.compose(*sub);V=[p.compose(*sub)for p in V]
 return {'context':ctx,'Q':Q,'P':P,'Pf':Pf,'V':V,'seconds':time.monotonic()-st}
