"""Fresh original first-I sources on the cubic-discriminant curve over QQ(q)."""
from pathlib import Path
import json,itertools,functools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def fresh_discriminant_sources(root):
 family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
 quadric=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
 ctx=fmpq_mpoly_ctx.get(tuple('w'+str(j)for j in range(9))+('rr','ri'));W=list(ctx.gens()[:9]);r,ri=ctx.gens()[-2:];zero=ctx.constant(0);one=ctx.constant(1);X=r*r+2*ri;Y=2*r+ri*ri
 pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def laurent(p):
  dd={}
  for m,c in p.to_dict().items():
   e=int(m[9])-int(m[10]);key=m[:9]+(max(e,0),max(-e,0));dd[key]=dd.get(key,fmpq(0))+c
  return ctx.from_dict(dd)
 def coefficient(s):return laurent(fmpq_mpoly(s,pc).compose(X,Y,zero))
 weights=[0,1,2,0,2,2,1,1,0];U=[ri**a*w for a,w in zip(weights,W)];free=[0,1,3,4,5,6,8,9,11];L=[[coefficient(s)for s in row]for row in family['linear_rows']];ell=[sum((row[k]*U[j]for j,k in enumerate(free)),zero)for row in L];V=[zero]*12
 for j,k in enumerate(free):V[k]=U[j]
 V[0]=V[0]+ell[0]/2;V[7]=-ell[0]/4;V[2]=laurent(-X*ell[0]/2-3*ell[1]/2);V[10]=-ell[2]
 assert all(not laurent(sum((a*b for a,b in zip(row,V)),zero))for row in L)
 assert not laurent(V[0]+2*V[7]-U[0]) and all(not laurent(V[k]-U[j])for j,k in enumerate(free)if j>0)
 C=[[zero]*12 for _ in range(12)]
 for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=laurent(sum((coefficient(s)*V[k]for k,s in enumerate(row)if s!='0'),zero));C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return laurent(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero))
 qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
 Q=[laurent(fmpq_mpoly(s,qc).compose(*(V+[X,Y,zero])))for s in quadric['known_six_quadrics']+[v['quadric']for v in quadric['records']]+[quadric['reflected_quadric']]]
 target=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));scales=[]
 def descend(p):
  dd=p.to_dict();emin=min((int(m[9])-int(m[10])for m in dd),default=0);out={}
  for m,c in dd.items():
   e=int(m[9])-int(m[10])-emin;assert e%3==0;out[(e//3,)+m[:9]]=c
  scales.append(emin);return target.from_dict(out)
 qout=list(map(descend,Q));pout=descend(pf(tuple(range(6))));pfout=[descend(pf(ix))for ix in itertools.combinations(range(12),8)]
 assert pout and len(qout)==15 and len(pfout)==495
 return {'context':target,'Q':qout,'P':pout,'Pf':pfout,'weights':weights,'removed_r_powers':scales}
