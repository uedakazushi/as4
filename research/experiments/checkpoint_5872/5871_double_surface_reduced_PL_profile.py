from pathlib import Path
import sys,json,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5870_double_surface_conditional_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));
for kval,tval in[(2,9),(3,9),(2,7),(2,2)]:
 W=small.gens();sub=list(W)+[small.constant(kval),small.constant(tval)];pols=[fmpq_mpoly(p,cx).compose(*sub)for p in d['quadrics']+d['border_Phi']+[d['P']]];sources=[q*W[i]*W[j]for q in pols[:15]for i in range(9)for j in range(i,9)]+pols[15:30];targets=[pols[-1]*w for w in W];mons=sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),4)});wh={e:i for i,e in enumerate(mons)};prime=1009
 def vector(p):
  v=[0]*495
  for ex,c in p.to_dict().items():v[wh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 A=nmod_mat([vector(p)for p in sources],prime);R,rank=A.rref();piv=[next(j for j in range(495)if R[i,j])for i in range(rank)];B=[]
 for j,p in enumerate(targets):
  v=vector(p)
  for i,col in enumerate(piv):
   c=v[col]
   if c:v=[(a-c*int(R[i,z]))%prime for z,a in enumerate(v)]
  B.append(v+[1 if i==j else 0 for i in range(9)])
 RR,rr=nmod_mat(B,prime).rref();lines=[[int(RR[i,495+j])for j in range(9)]for i in range(9)if not any(RR[i,j]for j in range(495))];print('CONDITIONAL_DOUBLE_PL_PROFILE',kval,tval,'rank',rank,'PLnecess',len(lines),'linears',lines,'seconds',time.monotonic()-st,flush=True)
