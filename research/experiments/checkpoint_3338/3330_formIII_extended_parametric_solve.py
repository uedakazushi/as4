from pathlib import Path
import json,gzip,time,itertools,pickle,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();prime=1000000007;point=3;meta=json.loads(Path('work/3325_formIII_parity_even_macaulay_GF.json').read_text());raw=json.loads(gzip.decompress(Path('work/3325_formIII_parity_even_normalized.data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(p,ctx)for p in raw['forms']];indices=meta['pivot_source_indices'];sources=[pf[i]*g[j]for i,j in indices];targets=[P*f*f for f in forms];n=len(sources)
def coeffs(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[int(m[-1])]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 return dd
ds=[coeffs(p)for p in sources+targets];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)}
def peval(co,at):
 ans=0
 for k in range(max(co),-1,-1):ans=(ans*at+co.get(k,0))%prime
 return ans
M=nmod_mat(len(mons),n,prime)
for j,dd in enumerate(ds[:n]):
 for m,co in dd.items():M[where[m],j]=peval(co,3)
R,rank=M.transpose().rref();assert rank==n;rows=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 rows.append(j);j+=1
print('MINOR_SELECTION',n,len(mons),'rows',len(rows),time.monotonic()-st,flush=True);rwhere={mons[k]:i for i,k in enumerate(rows)};degree=max(k for dd in ds for m,co in dd.items()for k in co);AC=[nmod_mat(n,n,prime)for k in range(degree+1)];BC=[nmod_mat(n,8,prime)for k in range(degree+1)]
for j,dd in enumerate(ds):
 for m,co in dd.items():
  row=rwhere.get(m)
  if row is None:continue
  for k,c in co.items():
   if j<n:AC[k][row,j]=c
   else:BC[k][row,j-n]=c
print('POLYNOMIAL_MATRIX_READY',n,'degree',degree,time.monotonic()-st,flush=True)
def evaluate(Cs,at):
 out=Cs[-1]
 for C in reversed(Cs[:-1]):out=out*at+C
 return out
samples=json.loads(gzip.decompress(Path('work/3328_formIII_even_parametric_samples.json.gz').read_bytes()))['samples']
for at in range(35,291):
 ts=time.monotonic();A=evaluate(AC,at);B=evaluate(BC,at)
 try:W=A.solve(B)
 except ZeroDivisionError:print('SINGULAR_POINT',at,flush=True);continue
 assert A*W==B
 if at in [35]:
  full=nmod_mat(len(mons),n,prime);tb=nmod_mat(len(mons),8,prime)
  for j,dd in enumerate(ds):
   for m,co in dd.items():
    if j<n:full[where[m],j]=peval(co,at)
    else:tb[where[m],j-n]=peval(co,at)
  assert full*W==tb
 samples.append({'lambda':at,'W':[[int(W[i,j])for j in range(8)]for i in range(n)]});print('PARAMETRIC_EVALUATION_SOLVE',at,'elapsed',time.monotonic()-ts,'total',time.monotonic()-st,flush=True)
 if at%16==2 or at==290:Path('work/3330_formIII_even_parametric_samples.json.gz').write_bytes(gzip.compress(json.dumps({'status':'FINITE_FIELD_EVALUATED_MINOR_SOLVES_NOT_GLOBAL_IDENTITIES','prime':prime,'sources':indices,'compact_rows':[list(mons[k])for k in rows],'coefficient_degree':degree,'samples':samples,'seconds':time.monotonic()-st},default=int).encode(),compresslevel=1))
 if time.monotonic()-st>270:break
