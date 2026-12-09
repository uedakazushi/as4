import runpy,json,itertools,time,gzip
from pathlib import Path
from functools import lru_cache
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py');globals().update(ns)
from flint import nmod_mat
start2=time.monotonic();zero=(0,0)
def addp(a,b):
 out=dict(a)
 for m,c in b.items():
  q=out.get(m,F.zero)+c
  if q:out[m]=q
  elif m in out:del out[m]
 return out
def scp(a,c):
 out={}
 for m,q in a.items():
  z=q*c
  if z:out[m]=z
 return out
def mulp(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=(ma[0]+mb[0],ma[1]+mb[1]);q=out.get(m,F.zero)+ca*cb
   if q:out[m]=q
   elif m in out:del out[m]
 return out
def shf(a,m):return{(k[0]+m[0],k[1]+m[1]):c for k,c in a.items()}
Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]};values={1:{zero:(F.one-r)/4},2:{zero:lambdaF},8:{zero:(F.one+3*r)/8},9:{zero:mu},11:{(1,0):F.one}};values.update({j:{(1,0):c}for j,c in Fs.items()});values.update({j:{(0,1):c}for j,c in Gs.items()});CP=[[{}for j in range(12)]for i in range(12)]
for row,(i,j)in zip(N,PAIRS):
 q={}
 for k,c in enumerate(row):
  if c:q=addp(q,scp(values[k],F(B(c))))
 CP[i][j]=q;CP[j][i]=scp(q,-F.one)
@lru_cache(None)
def pp(ix):
 if not ix:return{zero:F.one}
 if len(ix)==2:return CP[ix[0]][ix[1]]
 out={}
 for j in range(1,len(ix)):out=addp(out,scp(mulp(CP[ix[0]][ix[j]],pp(ix[1:j]+ix[j+1:])),F(-1 if j%2==0 else 1)))
 return out
Pf=pp(tuple(range(6)));original=[(list(ix),pp(ix))for ix in itertools.combinations(range(12),8)];print('TWO_VAR_ORIGINAL_PFAFFIANS_READY',time.monotonic()-start2,flush=True)
base_targets=[{(1,1):F.one,zero:-F.one},{(3,0):F.one,zero:-f}];embedding=json.load(open('work/2364_binary_fixed_B_reduction_probe.json'))['embedding'];prime,eta_mod,mu_mod,r_mod=embedding;cache={}
def sampleB(c):
 assert not c.imag
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(3,m[0],prime)for m,a in q.to_dict().items())%prime
 return ev(c.real)*pow(ev(c.den),-1,prime)%prime
def sampleH(c):return(sampleB(c.a)+eta_mod*sampleB(c.b))%prime
def sample(c):
 i=id(c)
 if i not in cache:cache[i]=(sampleH(c.a)+r_mod*sampleH(c.b))%prime
 return cache[i]
def encode(c):return[str(s.cancel(B.to_sympy(q)))for q in [c.a.a,c.a.b,c.b.a,c.b.b]]
for power in [1,2]:
 ppow={zero:F.one}
 for k in range(power):ppow=mulp(ppow,Pf)
 targets=[mulp(ppow,q)for q in base_targets];maxdeg=max(sum(m)for q in targets for m in q);sources=[];meta=[]
 for ix,q in original:
  if not q:continue
  deg=max(map(sum,q));char=next(iter((m[0]+2*m[1])%3 for m in q));assert all((m[0]+2*m[1])%3==char for m in q)
  for a in range(maxdeg-deg+1):
   for b in range(maxdeg-deg-a+1):
    if(char+a+2*b)%3:continue
    sources.append(shf(q,(a,b)));meta.append([ix,[a,b]])
 mons=sorted({m for q in sources+targets for m in q});mi={m:j for j,m in enumerate(mons)}
 def row(q,cols=None):
  lookup=mi if cols is None else{mons[j]:k for k,j in enumerate(cols)};out=[0]*len(lookup)
  for m,c in q.items():
   if m in lookup:out[lookup[m]]=sample(c)
  return out
 E,rank=nmod_mat([row(q)for q in sources],prime).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];tt=[row(q)for q in targets];co=nmod_mat([[r[j]for j in cc]+[0]*(E.nrows()-rank)for r in tt],prime);rem=nmod_mat(tt,prime)-co*E
 print('TWO_VAR_POWER',power,'RANK',rank,'MONOMIALS',len(mons),'MODULAR_MEMBERS',[not any(rem[k,j]for j in range(rem.ncols()))for k in range(2)],'SECONDS',time.monotonic()-start2,flush=True)
 if any(rem[k,j]for k in range(2)for j in range(rem.ncols())):continue
 ET,rank2=nmod_mat([row(q,cc)for q in sources],prime).transpose().rref();assert rank2==rank;rr=[next(j for j in range(ET.ncols())if ET[k,j])for k in range(rank)];rows=[]
 for monindex in cc:
  m=mons[monindex];rows.append({**{j:sources[n][m]for j,n in enumerate(rr)if m in sources[n]},**{rank+j:q[m]for j,q in enumerate(targets)if m in q}})
 for k in range(rank):
  i=next(i for i in range(k,rank)if rows[i].get(k));rows[k],rows[i]=rows[i],rows[k];inv=F.one/rows[k][k];rows[k]={j:c*inv for j,c in rows[k].items()}
  for i in range(k+1,rank):
   fac=rows[i].get(k)
   if not fac:continue
   for j,c in rows[k].items():
    q=rows[i].get(j,F.zero)-fac*c
    if q:rows[i][j]=q
    elif j in rows[i]:del rows[i][j]
 answers=[]
 for hidx,target in enumerate(targets):
  co=[F.zero]*rank
  for k in reversed(range(rank)):co[k]=rows[k].get(rank+hidx,F.zero)-sum((c*co[j]for j,c in rows[k].items()if k<j<rank),F.zero)
  actual={}
  for j,c in enumerate(co):
   if c:actual=addp(actual,scp(sources[rr[j]],c))
  assert actual==target,('Original2varidentity',hidx);answers.append([[meta[rr[j]],encode(c)]for j,c in enumerate(co)if c]);print('EXACT_ORIGINAL_TWO_VARIABLE_RESIDUAL_IDENTITY_PASS',hidx,'P_POWER',power,flush=True)
 report={'status':'PASS','scope':'EXACT originalPfaffian2varresidualNECESSITYconditionalon6ADlinearsalreadyproved;noambientclaimuntilAlinearsPASS','P_power':power,'targets':['Z*W-1','Z³-f'],'identities':answers,'elapsed_seconds':time.monotonic()-start2};Path('work/2371_binary_two_variable_residual_witness.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2).encode(),9,mtime=0));print('PASS TWO_VARIABLE_ORIGINAL_RANK6_RESIDUAL_NECESSITY',power,time.monotonic()-start2,flush=True);break
else:raise AssertionError('ResidualnecessitynotprovedwithboundedPpowers')
