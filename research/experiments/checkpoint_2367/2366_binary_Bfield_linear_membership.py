import runpy,json,time,itertools,gzip,hashlib
from pathlib import Path
from functools import lru_cache
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py');globals().update(ns)
from flint import nmod_mat
begin=time.monotonic();remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};zero=(0,)*8;Bvalues={1:(F.one-r)/4,2:lambdaF,8:(F.one+3*r)/8,9:mu}
def addpoly(a,b):
 out=dict(a)
 for mon,co in b.items():
  value=out.get(mon,F.zero)+co
  if value:out[mon]=value
  elif mon in out:del out[mon]
 return out
def scale(a,co):return{m:v*co for m,v in a.items()if v*co}
def mulpoly(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   mon=tuple(x+y for x,y in zip(ma,mb));co=out.get(mon,F.zero)+ca*cb
   if co:out[mon]=co
   elif mon in out:del out[mon]
 return out
CP=[[{}for j in range(12)]for i in range(12)]
for row,(i,j)in zip(N,PAIRS):
 out={}
 for k,co in enumerate(row):
  if not co:continue
  c=F(B(co))
  if k in loc:mon=tuple(int(l==loc[k])for l in range(8));out[mon]=out.get(mon,F.zero)+c
  else:out[zero]=out.get(zero,F.zero)+c*Bvalues[k]
 out={m:c for m,c in out.items()if c};CP[i][j]=out;CP[j][i]={m:-c for m,c in out.items()}
@lru_cache(None)
def pp(ix):
 if not ix:return{zero:F.one}
 if len(ix)==2:return CP[ix[0]][ix[1]]
 out={}
 for j in range(1,len(ix)):out=addpoly(out,scale(mulpoly(CP[ix[0]][ix[j]],pp(ix[1:j]+ix[j+1:])),F(-1 if j%2==0 else 1)))
 return out
Ppoly=pp(tuple(range(6)));fw=[5,1,0,3,2,4,5,2,1,1,0,3];allsource=[(ix,pp(ix))for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3 in [0,1]];print('NATIVE_BFIELD_ORIGINAL_POLYNOMIALS_READY',len(allsource),'SECONDS',time.monotonic()-begin,flush=True)
Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]};assert Gs[10].norm().norm()
def var(j):return{tuple(int(i==loc[j])for i in range(8)):F.one}
targetsA=[mulpoly(Ppoly,addpoly(var(j),scale(var(11),-Fs[j])))for j in [0,4,7]];targetsD=[mulpoly(Ppoly,addpoly(var(j),scale(var(10),-Gs[j]/Gs[10])))for j in [3,5,6]]
emb=json.load(open('work/2364_binary_fixed_B_reduction_probe.json'))['embedding'];prime,eta_mod,mu_mod,r_mod=emb

def sampleB(co):
 def ev(poly):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(3,mon[0],prime)for mon,c in poly.to_dict().items())%prime
 assert not co.imag
 return ev(co.real)*pow(ev(co.den),-1,prime)%prime
def sampleH(co):return(sampleB(co.a)+eta_mod*sampleB(co.b))%prime
def sample(co):return(sampleH(co.a)+r_mod*sampleH(co.b))%prime

def encodeBase(co):return str(s.cancel(B.to_sympy(co)))
def encode(co):return[encodeBase(co.a.a),encodeBase(co.a.b),encodeBase(co.b.a),encodeBase(co.b.b)]
records=[]
for name,char,targets in [('A',0,targetsA),('D',1,targetsD)]:
 sources=[q for ix,q in allsource if sum(fw[j]for j in ix)%3==char];ixs=[list(ix)for ix,q in allsource if sum(fw[j]for j in ix)%3==char];mons=sorted({m for q in sources+targets for m in q},key=lambda m:(-sum(m),m));mi={m:j for j,m in enumerate(mons)}
 def modrow(q,columns=None):
  lookup=mi if columns is None else{mons[j]:k for k,j in enumerate(columns)};out=[0]*len(lookup)
  for m,c in q.items():
   if m in lookup:out[lookup[m]]=sample(c)
  return out
 E,rank=nmod_mat([modrow(q)for q in sources],prime).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];order=sorted(range(len(sources)),key=lambda j:len(sources[j]));ET,rank2=nmod_mat([modrow(sources[j],cc)for j in order],prime).transpose().rref();assert rank2==rank;rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del E,ET
 rows=[]
 for moncol in cc:
  mon=mons[moncol];row={j:sources[n][mon]for j,n in enumerate(rr)if mon in sources[n]};row.update({rank+j:q[mon]for j,q in enumerate(targets)if mon in q});rows.append(row)
 print('BFIELD_EXACT_LINEAR_SYSTEM',name,'RANK',rank,'MONOMIALS',len(mons),'SECONDS',time.monotonic()-begin,flush=True)
 for k in range(rank):
  candidates=[i for i in range(k,rank)if rows[i].get(k)];assert candidates,('Genericmatrixsingular',name,k);best=min(candidates,key=lambda j:len(rows[j]));rows[k],rows[best]=rows[best],rows[k];pivot=rows[k][k];assert pivot.norm().norm();inverse=F.one/pivot;rows[k]={j:c*inverse for j,c in rows[k].items()}
  for i in range(k+1,rank):
   factor=rows[i].get(k)
   if not factor:continue
   for j,c in rows[k].items():
    value=rows[i].get(j,F.zero)-factor*c
    if value:rows[i][j]=value
    elif j in rows[i]:del rows[i][j]
  if k%20==0:print('BFIELD_EXACT_PIVOT',name,k,'SECONDS',time.monotonic()-begin,flush=True)
 answers=[]
 for hidx,target in enumerate(targets):
  co=[F.zero]*rank
  for k in reversed(range(rank)):co[k]=rows[k].get(rank+hidx,F.zero)-sum((c*co[j]for j,c in rows[k].items()if k<j<rank),F.zero)
  total={}
  for q,c in zip((sources[j]for j in rr),co):
   if c:total=addpoly(total,scale(q,c))
  assert total==target,('OriginalBfieldidentityFAIL',name,hidx);answers.append([[rr[k],encode(c)]for k,c in enumerate(co)if c]);print('EXACT_ORIGINAL_BFIELD_P_LINEAR_IDENTITY_PASS',name,hidx,'SECONDS',time.monotonic()-begin,flush=True)
 records.append({'block':name,'indices':ixs,'identities':answers,'rank':rank,'pivot_source_rows':rr});Path('work/2366_binary_Bfield_linear_witness.json.gz').write_bytes(gzip.compress(json.dumps({'scope':'EXACToriginalPfaffianidentitiesoverprovenBquadraticfield;noambientcompleteuntil2varresidualchecked','status':'PASS','records':records,'elapsed_seconds':time.monotonic()-begin},indent=2).encode(),9,mtime=0))
print('PASS GENERIC_BFIELD_P_SIX_REMAINING_LINEAR_RELATIONS',time.monotonic()-begin,flush=True)
