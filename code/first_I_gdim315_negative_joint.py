"""Native six-dimensional negative-first linear phase on the admissible cubic sheet."""
import itertools
import json
from functools import cache
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_gdim310_mixed_incidence import (
    A,B,BASE,C,O,Z,eliminate,first,h,j,joint,normal,p,specialize,strip,transform,u,
)
import verify_first_I_opposite_parent_curve as negative
@cache
def negative_source():
 theta0,pars=negative.marked_phase(True)
 # first beta scaling now last
 pi=(1,2,3,4,5,0)
 def co(f,i):
  return B.from_dict({m[:3]+(0,0,0):c for m,c in f.to_dict().items()if m[i+3]})
 theta=[[co(f,i) for i in pi] for f in theta0]
 data=json.loads(first.DATA.read_text());xs=[(1-h*h*p,h),(h-p,O),(u*u+1,u)]
 entries=transform([fmpq_mpoly(z,first.ORIGINAL)for row in data['global_kernel_numerator']for z in row],xs)
 M={ix:[sum((e*q[i] for e,q in zip(entries[12*n:12*n+12],theta)),Z)for i in range(6)]for n,ix in enumerate(first.TWELVE)}
 F=transform(sum(first.frame(),[]),xs[:2]+[(u,O),(O,O),(O,O)]);frame=[F[n:n+12]for n in range(0,len(F),12)]
 nz=(Z,O,-u,Z)
 def contract(w):return [sum((a*b*c for (a,b),c in zip(itertools.product(nz,w),col)),Z)for col in zip(*frame)]
 raw=contract((A,Z,C,O));vv=[-j*q if n<6 else q for n,q in enumerate(raw)]
 a1,a2=contract((O,Z,Z,Z)),contract((Z,Z,O,Z));eq=[[Z]*6 for i in range(12)];beta=[Z]*6
 for (m,k),row in M.items():
  pair=(a1[m]*a2[k]-a1[k]*a2[m])*(int(k<6)-int(m>=6))
  for i,q in enumerate(row):eq[m][i]+=vv[k]*q;eq[k][i]-=vv[m]*q;beta[i]+=pair*q
 return [strip(r,BASE)for r in eq+[beta]],theta
def negative_chart(images,units):
 rows,frame=negative_source();rr=specialize(rows,images,units)
 # pad sixth column with zero to reuse elimination
 rr=[r[:5]+[Z,r[5]]for r in rr];remain,free,piv=eliminate(rr[:12],units);free=[i for i in free if i!=5]+[6];n=len(free)
 extended=[r[:5]+[Z,r[5]]for r in frame];span=joint.backsolve(piv+[(5,[Z]*5+[O,Z])],free,Z,O)
 coeff=transform(sum(extended,[]),images);phase=strip([sum((q*span[k][l]for k,q in enumerate(coeff[i:i+7])),Z)for i in range(0,len(coeff),7)for l in range(n)],units)
 S=fmpq_mpoly_ctx.get(B.names()+tuple('t'+str(i)for i in range(n)));lift=lambda q:S.from_dict({m+(0,)*n:v for m,v in q.to_dict().items()});T=S.gens()[-n:]
 lin=lambda q:sum((lift(r)*g for r,g in zip(q,T)),S.constant(0))
 beta=normal(rr[-1],piv,units)
 return S,lift,[lin(phase[i:i+n])for i in range(0,len(phase),n)],{k:lin([r[i]for i in free]) for k,r in remain.items()},lin([beta[i]for i in free])
