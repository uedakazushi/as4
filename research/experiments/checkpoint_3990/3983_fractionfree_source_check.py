from pathlib import Path
import json,gzip,time,functools,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3979_parsed_trace_functions.json.gz').read_bytes()));C=fmpq_mpoly_ctx.get(('x','y','t'));A=[(fmpq_mpoly(n,C),fmpq_mpoly(d,C))for n,d in D['functions']];one=C.constant(1)
def lcd(rows):
 d=one
 for n,e in rows:d=d*(e//d.gcd(e))
 return d/d.leading_coefficient()
s0=lcd(A[:6]);den=lcd(A[6:]);K=fmpq_mpoly_ctx.get(('h','x','y','t'));h=K.gens()[0]
def lift(a):return K.from_dict({(0,)+tuple(map(int,e)):c for e,c in a.to_dict().items()})
NN=[sum((lift(n*(den//d))*h**j for j,(n,d)in enumerate(A[6+6*i:12+6*i])),K.constant(0))for i in range(8)]+[lift(den)];F=lift(s0)*h**6+sum((lift(n*(s0//d))*h**j for j,(n,d)in enumerate(A[:6])),K.constant(0));print('FRACTIONFREE_INPUT',len(F),max(map(len,NN)),'denlen',len(den),'seconds',time.monotonic()-st,flush=True);raw=json.loads(gzip.decompress(Path('work/3962_fresh_compact_sources.json.gz').read_bytes()));src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));free=[0,1,3,4,5,6,8,9,11];indices=[int(a)for a in sys.argv[1:]]or[0]
@functools.cache
def mon(ex):
 z=K.constant(1)
 for a,n in zip(NN,ex):
  if n:z*=a**n
 return z
for j in indices:
 q=fmpq_mpoly(raw['source'][j],src);group={}
 for e,c in q.to_dict().items():
  ex=tuple(int(e[k])for k in free);assert sum(ex)==sum(e[:12]);pa=(0,)+tuple(int(n)for n in e[12:]);group[ex]=group.get(ex,K.constant(0))+K.from_dict({pa:c})
 print('FRACTIONFREE_SOURCE_BEGIN',j,'Vmons',len(group),'seconds',time.monotonic()-st,flush=True);z=sum((co*mon(ex)for ex,co in group.items()),K.constant(0));print('FRACTIONFREE_SOURCE_NUMERATOR',j,'terms',len(z),'seconds',time.monotonic()-st,flush=True);quot,rem=divmod(z,F);assert not rem,('nonzero exact source remainder',j);print('FRACTIONFREE_SOURCE_IDENTITY_PASS',j,'quotterms',len(quot),'seconds',time.monotonic()-st,flush=True)
