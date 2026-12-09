from pathlib import Path
import sys,json,gzip,time,itertools,sympy as s
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,fmpq
st=time.monotonic();meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());raw=json.loads(gzip.decompress(Path('work/3323_formIII_double_parity_sparse.data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();sign=meta['compact_sign'];pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx)
def strip(p):
 if not p:return p
 k=int(p.term_content().monoms()[0][-1]);p=p//g[-1]**k
 for f in [g[-1]-1,g[-1]+1]:
  while p:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()
pf=[strip(p)for p in pf];P=strip(P);src=[(i,j)for i in range(495)for j in range(12)if sign[j]*meta['pf_parity'][i]==1 and pf[i]]
# Projected eight plane forms, expressed in standard compact eigen coordinates.
ell=s.Symbol('ell');act=json.loads(Path('work/3321_formIII_full_kernel_involution.json').read_text());T=s.Matrix([[s.sympify(c)for c in row]for row in act['T_normalized']]);model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:i=r['coordinate'];H[i,10]=-s.sympify(r['intercept_v10']);H[i,11]=-s.sympify(r['slope_v11'])
Einv=s.Matrix([[s.sympify(c)for c in row]for row in meta['compact_E_inverse']]);J=[1,2,3,4,5,7,8,9];forms=[];origin=[]
for sg in [1,-1]:
 R=(H.extract(J,range(12))*(s.eye(12)+sg*T)/2).applyfunc(s.cancel)
 for i in R.subs(ell,2).T.rref()[1]:
  row=(R[i,:]*Einv).applyfunc(s.cancel);den=s.lcm([s.denom(c)for c in row]);co=[s.Poly(s.cancel(c*den),ell)for c in row];terms={}
  for j,cc in enumerate(co):
   for (e,),v in cc.terms():m=[0]*13;m[j]=1;m[-1]=e;terms[tuple(m)]=terms.get(tuple(m),0)+v
  form=ctx.from_dict({m:str(c)for m,c in terms.items()}) if False else sum((ctx.constant(fmpq(str(c)))*ctx.from_dict({m:1})for m,c in terms.items()),ctx.constant(0));forms.append(strip(form));origin.append((sg,J[i]))
Path('work/3325_formIII_parity_even_normalized.data.json.gz').write_bytes(gzip.compress(json.dumps({'pf':[str(p)for p in pf],'P':str(P),'forms':[str(p)for p in forms],'sources':src,'forms_origin':origin}).encode()));print('NORMALIZED_NATIVE',sum(len(p.to_dict())for p in pf),'sources',len(src),'Pterms',len(P.to_dict()),'formterms',[len(p.to_dict())for p in forms],time.monotonic()-st,flush=True)
point=3;prime=1000000007;sp=list(g);sp[-1]=ctx.constant(point);ss=[pf[i].compose(*sp)*g[j]for i,j in src];tt=[P.compose(*sp)*p.compose(*sp)**2 for p in forms]
def vals(p):return {m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.to_dict().items()}
ds=[vals(p)for p in ss+tt];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};M=nmod_mat(len(mons),len(ds),prime)
for j,dd in enumerate(ds):
 for m,c in dd.items():M[where[m],j]=c
print('PARITY_EVEN_MATRIX',len(mons),len(src),time.monotonic()-st,flush=True);RR,rank=M.rref();pivot=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 pivot.append(j);j+=1
source_piv=[(i,c)for i,c in enumerate(pivot)if c<len(src)];target_piv=[(i,c)for i,c in enumerate(pivot)if c>=len(src)];assert not target_piv
W=nmod_mat(len(src),8,prime)
for i,c in source_piv:
 for k in range(8):W[c,k]=RR[i,len(src)+k]
A=nmod_mat([[M[i,c]for _,c in source_piv]for i in range(len(mons))],prime);Ws=nmod_mat([[W[c,k]for k in range(8)]for _,c in source_piv],prime);BB=nmod_mat([[M[i,len(src)+k]for k in range(8)]for i in range(len(mons))],prime);assert A*Ws==BB
used=[j for j in range(len(src))if any(W[j,k]for k in range(8))];rec={'status':'GF_POINT_EVEN_MODULE_SOURCE_IDENTITIES_VERIFIED_NOT_GLOBAL_PROOF','point':point,'prime':prime,'component_count':len(mons),'source_count':len(src),'source_rank':len(source_piv),'used_source_count':len(used),'target_source_counts':[sum(bool(W[j,k])for j in range(len(src)))for k in range(8)],'pivot_source_indices':[src[c]for _,c in source_piv],'used_source_indices':[src[c]for c in used],'all_source_identities_checked':True,'seconds':time.monotonic()-st};Path('work/3325_formIII_parity_even_macaulay_GF.json').write_text(json.dumps(rec,indent=2)+'\n');print('EVEN_MODULE_COMPLETE', {k:v for k,v in rec.items()if k not in ['pivot_source_indices','used_source_indices']},flush=True)
