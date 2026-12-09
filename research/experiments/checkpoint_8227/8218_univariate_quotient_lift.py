"""Lift univariate xgcd through an actual linear tau component.

The specialization is solely an exact polynomial quotient computation. All
identities are lifted back to QQ[k,tau] and only proven S21 units are admitted.
"""
from pathlib import Path
import json,time,sys
from flint import fmpq_mpoly_ctx,fmpq_poly,fmpq
ctx=fmpq_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
def poly(N):return ctx.from_dict({(a,b):fmpq(str(q))for a,b,q in N})
def embed(p):return ctx.from_dict({(i,0):q for i,q in enumerate(p)if q})
def restrict(p,t0):
 c={}
 for(a,b),q in p.to_dict().items():c[a]=c.get(a,fmpq(0))+q*t0**b
 return fmpq_poly([c.get(i,0)for i in range(max(c,default=0)+1)])
def terms(p):return [[int(a),int(b),str(q)]for(a,b),q in p.to_dict().items()]
def solve(records):
 start=time.monotonic();carriers=[r for r in records if set(poly(r['N']).to_dict())<={(0,1),(0,0)} and(0,1)in poly(r['N']).to_dict()]
 if not carriers:return None
 C=carriers[0];carrier=poly(C['N']);cd=carrier.to_dict();t0=-cd.get((0,0),fmpq(0))/cd[(0,1)]
 rr=[]
 for A in records:
  if A['source']==C['source']:continue
  residual=restrict(poly(A['N']),t0)
  if residual:rr.append((A,residual))
 rr.sort(key=lambda x:(x[1].degree(),len(x[0]['N']),x[0]['source']))
 if not rr:return None
 selected=[];weights=[];G=fmpq_poly([])
 for A,p in rr:
  newG,a,b=G.xgcd(p)
  weights=[w*a for w in weights]+[b];selected.append(A);G=newG
  rest=G;exps=[0]*21
  for i,f in enumerate(SF):
   image=restrict(f,t0)
   if not image:raise ValueError('Carrier quotient kills a proven S21 unit')
   if image.degree()<=0:continue
   while rest and rest.degree()>=image.degree():
    q,r=divmod(rest,image)
    if r:break
    rest=q;exps[i]+=1
  if rest and rest.degree()==0:
   U=ctx.constant(rest[0])
   for f,e in zip(SF,exps):U*=f**e
   assert restrict(U,t0)==G
   lifted=[embed(w)for w in weights]
   diff=U-sum((w*poly(a['N'])for w,a in zip(lifted,selected)),zero)
   cw,rem=divmod(diff,carrier);assert not rem
   factor=rest[0];U=U/factor;lifted=[w/factor for w in lifted];cw=cw/factor
   final=[dict(source=a['source'],q=a['q'],e=a['e'],actual_N=a['N'],polynomial_weight=terms(w))for a,w in zip(selected+[C],lifted+[cw])if w]
   assert sum((poly(a['polynomial_weight'])*poly(a['actual_N'])for a in final),zero)==U
   return dict(status='POSITIVE_UNIVARIATE_XGCD_LIFT_REQUIRES_INDEPENDENT_SYMPY',word=C['word'],carrier=C['source'],quotient_tau=str(t0),target_unit_N=terms(U),target_known_S21_powers=exps,target_unit_rational='1',rational_normalization=str(rest[0]),coefficients=final,seconds=time.monotonic()-start,unknown_polynomial_inverse_used=False)
  if len(selected)>=6 or time.monotonic()-start>10:break
 return None
if __name__=='__main__':
 fresh=json.load(open(sys.argv[1]));by={}
 for a in fresh['records']:by.setdefault(a['word'],[]).append(a)
 candidates=[]
 for w,rr in by.items():
  r=solve(rr)
  if r:candidates.append(r);print('LIFTED_XGCD_UNIT',w,len(r['coefficients']),sum(len(a['polynomial_weight'])for a in r['coefficients']),r['seconds'],flush=True)
 result=dict(status='POSITIVE_QUOTIENT_LIFTS_OR_EMPTY_NO_NONMEMBERSHIP_CONCLUSION',input_raw_sha256=fresh['input_raw_sha256'],candidates=candidates)
 Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
