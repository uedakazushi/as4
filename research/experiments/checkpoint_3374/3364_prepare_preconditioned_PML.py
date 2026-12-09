from pathlib import Path
import json,gzip,time,sys,itertools
import sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();prime=998244353;ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();ell=s.Symbol('ell');raw=json.loads(gzip.decompress(Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').read_bytes()));data=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());act=json.loads(Path('work/3321_formIII_full_kernel_involution.json').read_text());model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());elim=json.loads(Path('work/3363_formIII_universal_unit_Markowitz.json').read_text());keys=elim['remaining_source_keys'];assert len(keys)==1665

def strip(p):
 if not p:return p
 k=int(p.term_content().monoms()[0][-1]);p=p//g[-1]**k
 for f in [g[-1]-1,g[-1]+1]:
  while p:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()
pf=[strip(fmpq_mpoly(p,ctx))for p in raw['pf']];P=strip(fmpq_mpoly(raw['P'],ctx));T=s.Matrix([[s.sympify(c)for c in row]for row in act['T_normalized']]);H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:i=r['coordinate'];H[i,10]=-s.sympify(r['intercept_v10']);H[i,11]=-s.sympify(r['slope_v11'])
Einv=s.Matrix([[s.sympify(c)for c in row]for row in meta['compact_E_inverse']]);cf=[s.sympify(c)for c in data['column_contents']];Map=(Einv*s.diag(*[1/c for c in cf])).applyfunc(s.cancel);J=[1,2,3,4,5,7,8,9];forms=[];orig=[]
for sg in [1,-1]:
 RR=(H.extract(J,range(12))*(s.eye(12)+sg*T)/2*Map).applyfunc(s.cancel)
 for j,i in enumerate(J):
  row=RR[j,:]
  if row==s.zeros(1,12):continue
  den=s.lcm([s.denom(c)for c in row]);terms={}
  for k,co in enumerate(row):
   for(e,),v in s.Poly(s.cancel(co*den),ell,domain=s.QQ).terms():
    if not v:continue
    m=[0]*13;m[k]=1;m[-1]=e;terms[tuple(m)]=fmpq(str(v))
  f=strip(ctx.from_dict(terms));forms.append(f);orig.append((sg,i))
assert len(forms)==14;sources=[pf[k//12]*g[k%12]for k in keys];targets=[P*f*f for f in forms];ps=sources+targets;ds=[]
for p in ps:
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 ds.append(dd)
mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};entries=sum(len(dd)for dd in ds)
with open('work/3364_PML_preconditioned_M5.coo','w')as f:
 f.write(f'{prime} {len(ds)} {len(mons)} {entries}\n')
 for i,dd in enumerate(ds):
  for m,co in dd.items():f.write(f'{i} {where[m]} {max(co)+1} '+' '.join(str(co.get(k,0))for k in range(max(co)+1))+'\n')
rec={'status':'R_UNIT_SOURCE_PRECONDITIONED_ALL14_PLANE_PROJECTION_SQUARES_DISCOVERY_INPUT_NOT_PROOF','prime':prime,'source_keys':keys,'target_start':len(sources),'projected_forms_origin':orig,'rows':len(ds),'columns':len(mons),'compact_monomials':mons,'entries':entries,'coefficient_degree':max(k for dd in ds for co in dd.values()for k in co),'seconds':time.monotonic()-st};Path('work/3364_PML_preconditioned_M5.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');Path('work/3364_PML_preconditioned_native.json.gz').write_bytes(gzip.compress(json.dumps({'pf':[str(p)for p in pf],'P':str(P),'forms':[str(f)for f in forms],'source_keys':keys,'forms_origin':orig},default=int).encode()));print('PRECONDITIONED_PML_INPUT',len(ds),len(mons),entries,'paramdegree',rec['coefficient_degree'],time.monotonic()-st,flush=True)
