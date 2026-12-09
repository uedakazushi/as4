"""Bounded lifted Buchberger with saturation by the 21 proven units.

Every retained basis entry satisfies prod(SF**den)*p = sum(weights[i]*N[i]).
Only a constant basis polynomial yields a positive unit identity. Exhaustion or
timeouts never imply source-module nonmembership. The output is independently
checked before any matrix operation.
"""
from pathlib import Path
import sys,json,time,resource,heapq
from flint import fmpq_mpoly_ctx,fmpq
ctx=fmpq_mpoly_ctx.get(('k','tau'),ordering='degrevlex')
zero=ctx.constant(0);one=ctx.constant(1);k,t=ctx.gens()
SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
start=time.monotonic();ticks=0
def degree(p):return max((sum(m)for m in p.monoms()),default=-1)
def guard(polys=()):
 global ticks
 ticks+=1
 if time.monotonic()-start>10 or resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>700*1024:raise RuntimeError('bounded time or RSS')
 if sum(len(p)for p in polys)>16000 or any(degree(p)>160 for p in polys):raise RuntimeError('bounded polynomial support/degree')
 if ticks%10==0:
  for p in polys:
   for c in p.coeffs():
    if len(str(c))>2600:raise RuntimeError('bounded coefficient height')
def mul(p,q):
 guard((p,q))
 if len(p)*len(q)>300000:raise RuntimeError('bounded multiplication support forecast')
 r=p*q;guard((r,));return r
power_cache={}
def product(exps):
 key=tuple(exps)
 if key in power_cache:return power_cache[key]
 if any(e<0 for e in exps)or sum(e*degree(f)for e,f in zip(exps,SF))>128:raise RuntimeError('bounded known-unit denominator')
 p=one
 for f,e in zip(SF,exps):
  for _ in range(e):p=mul(p,f)
 power_cache[key]=p;return p
def combine(A,a,B,b):
 # Shared known-unit denominator; no arbitrary polynomial is inverted.
 p=mul(a,A[0])+mul(b,B[0]);exps=[max(x,y)for x,y in zip(A[2],B[2])]
 aa=mul(a,product([z-x for z,x in zip(exps,A[2])]))
 bb=mul(b,product([z-x for z,x in zip(exps,B[2])]))
 weights=[mul(aa,x)+mul(bb,y)for x,y in zip(A[1],B[1])]
 guard([p]+weights);return[p,weights,exps]
def normalize(A):
 p,weights,exps=A
 if not p:return A
 for i,f in enumerate(SF):
  while True:
   guard([p]+weights);q,r=divmod(p,f)
   if r:break
   p=q;exps[i]+=1
   if exps[i]>64:raise RuntimeError('bounded unit exponent')
 lc=next(iter(p.coeffs()));p=p/lc;weights=[w/lc for w in weights]
 guard([p]+weights);return[p,weights,exps]
def reduce(A,basis):
 changed=True
 while A[0] and changed:
  changed=False
  for B in basis:
   guard([A[0],B[0]]);q,r=divmod(A[0],B[0])
   if q:A=combine(A,one,B,-q);changed=True
   if not A[0]:break
 return normalize(A)
def terms(p):return [[int(a),int(b),str(c)]for(a,b),c in p.to_dict().items()]
def solve(records):
 global start
 n=len(records);basis=[];pairs=[];serial=0;processed=0
 def add(A):
  nonlocal serial
  A=reduce(A,basis)
  if not A[0]:return None
  if degree(A[0])==0:return A
  if len(basis)>=40:raise RuntimeError('bounded basis count')
  j=len(basis);m=next(iter(A[0].monoms()))
  for i,B in enumerate(basis):
   bm=next(iter(B[0].monoms()));lcm=tuple(max(a,b)for a,b in zip(m,bm))
   heapq.heappush(pairs,(sum(lcm),serial,i,j,lcm));serial+=1
  basis.append(A);return None
 answer=None
 for i,r in enumerate(records):
  p=ctx.from_dict({(a,b):fmpq(str(c))for a,b,c in r['N']})
  weights=[one if z==i else zero for z in range(n)]
  answer=add(normalize([p,weights,[0]*21]))
  if answer:break
 while answer is None and pairs:
  guard();_,_,i,j,lcm=heapq.heappop(pairs);processed+=1
  if processed>500:raise RuntimeError('bounded S-pair count')
  A,B=basis[i],basis[j];am=next(iter(A[0].monoms()));bm=next(iter(B[0].monoms()))
  a=ctx.from_dict({tuple(z-x for z,x in zip(lcm,am)):1});b=-ctx.from_dict({tuple(z-x for z,x in zip(lcm,bm)):1})
  answer=add(combine(A,a,B,b))
 if answer:
  p,w,e=answer;U=product(e)*p
  # Same-library exact identity is an additional gate, not the independent audit.
  Ns=[ctx.from_dict({(a,b):fmpq(str(c))for a,b,c in r['N']})for r in records]
  assert sum((mul(a,b)for a,b in zip(w,Ns)),zero)==U
  return dict(status='POSITIVE_LIFTED_KNOWN_S21_UNIT_IDENTITY_INDEPENDENT_CHECK_PENDING',target_unit_N=terms(U),target_known_S21_powers=e,coefficients=[dict(source=r['source'],q=r['q'],e=r['e'],actual_N=r['N'],polynomial_weight=terms(a))for r,a in zip(records,w)if a],basis_count=len(basis),S_pairs=processed,unknown_polynomial_inverse_used=False)
 return dict(status='BOUNDED_NO_CONSTANT_BASIS_FOUND_NO_NONMEMBERSHIP_CLAIM',basis_count=len(basis),S_pairs=processed)
if __name__=='__main__':
 resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
 row=json.load(open(sys.argv[1]));out=dict(input_raw_sha256=row['input_raw_sha256'],word=row['word'])
 try:out.update(solve(row['records']))
 except (RuntimeError,MemoryError)as e:out.update(status='BOUNDED_SEARCH_STOP_NO_MEMBERSHIP_CONCLUSION',reason=str(e))
 out['seconds']=time.monotonic()-start
 Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
