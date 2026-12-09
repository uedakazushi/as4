from pathlib import Path
exec(Path('work/5558_K_deformation_Zmi_flat_filtration.py').read_text())
from flint import fmpq_poly,fmpq
z=fmpq_poly();o=fmpq_poly([1]);GP0=(z,z);GP1=(o,z)
def nz(a):return bool(a[0])or bool(a[1])
def deg(a):return max(a[0].degree(),a[1].degree())
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def norm(a):return a[0]*a[0]+a[1]*a[1]
def divrem(a,b):
 assert nz(b);d=norm(b);ar=a[0]*b[0]+a[1]*b[1];ai=a[1]*b[0]-a[0]*b[1];qr=divmod(ar,d)[0];qi=divmod(ai,d)[0];q=(qr,qi);r=sub(a,mul(b,q));assert not nz(r)or deg(r)<deg(b);return q,r
def exact(a,b):
 q,r=divrem(a,b);assert not nz(r);return q
def monic(a):
 if not nz(a):return a
 d=deg(a);ar,ai=a[0][d],a[1][d];nn=ar*ar+ai*ai;return((a[0]*ar+a[1]*ai)/nn,(a[1]*ar-a[0]*ai)/nn)
def gcd(a,b):
 while nz(b):a,b=b,divrem(a,b)[1]
 return monic(a)
def key(a):
 a=monic(a);return(str(a[0]),str(a[1]))
def enc(a):return{'real':list(map(str,a[0].coeffs())),'imag':list(map(str,a[1].coeffs()))}
def uni(pp):return fmpq_poly([pp.to_dict().get((j,),0)for j in range(max(0,int(pp.degrees()[0]))+1)])
cache={};desired={}
def parts(v):
 kk0=(str(v.real),str(v.imag),str(v.den))
 if kk0 not in cache:
  n=(uni(v.real),uni(v.imag));d=(uni(v.den),z);g=gcd(n,d);cache[kk0]=(exact(n,g),exact(d,g))
 return cache[kk0]
def put(a):
 if nz(a)and deg(a)>0:a=monic(a);desired[key(a)]=a
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(parts(v)[1])
 else:walk(v.a);walk(v.b)
for v in ww+[v for sp in spaces.values()for row in sp for v in row]+[v for pt in newpoints for v in pt]+[Q0.square]:walk(v)
for rows in data['representatives'].values():
 for row in rows:
  for v in row.values():walk(v)
for v in norms+[Q0.square]:
 if not isinstance(v,GaussianMultivariateFraction):v=full_norm(v)
 n,d=parts(v);put(n);put(d)
print('NATIVE_GAUSSIAN_REDUCED_SOURCE_POLYNOMIALS',len(desired),len(cache),time.monotonic()-st,flush=True)
r1=(fmpq_poly([-7,1]),fmpq_poly([24]));r2=(fmpq_poly([fmpq(-7,625),1]),fmpq_poly([fmpq(-24,625)]));domainD=mul(r1,r2)
pool={};supports={}
def qqkey(f):f=f/f.leading_coefficient();return tuple(map(str,f.coeffs()))
for gp in list(desired.values())+[domainD]:
 nn=norm(gp);co,fs=nn.factor();back=fmpq_poly([co]);ks=[]
 for f,e in fs:
  back*=f**e
  if f.degree()==0:continue
  f=f/f.leading_coefficient();k0=qqkey(f);ks.append(k0)
  pool.setdefault(k0,{'poly':f,'witnesses':[]})['witnesses'].append(gp)
 assert back==nn;supports[key(gp)]=ks
print('QQ_IRREDUCIBLE_FACTOR_POOL',len(pool),time.monotonic()-st,flush=True)
def fromsym(poly):
 aa=[];bb=[]
 for c in reversed(poly.all_coeffs()):
  ar,ai=S.expand(c).as_real_imag();aa.append(fmpq(str(ar)));bb.append(fmpq(str(ai)))
 return monic((fmpq_poly(aa),fmpq_poly(bb)))
for ix,(k0,item)in enumerate(pool.items()):
 f=item['poly'];fg=(f,z);rs=None
 for witness in item['witnesses']:
  h=gcd(fg,witness)
  if 0<deg(h)<f.degree():
   assert 2*deg(h)==f.degree();rs=[h,monic(exact(fg,h))];break
 if rs is None:
  if f.degree()%2:rs=[monic(fg)]
  else:
   sp=S.Poly(sum(S.Rational(str(c))*us**j for j,c in enumerate(f.coeffs())),us,domain=S.QQ_I);co,ff=sp.factor_list();assert all(e==1 for g,e in ff);rs=[fromsym(g)for g,e in ff]
 back=GP1
 for r in rs:back=mul(back,r)
 assert monic(back)==monic(fg);item['Gaussian_factors']=rs
 print('NATIVE_GAUSSIAN_SPLIT',ix,'QQdegree',f.degree(),'pieces',list(map(deg,rs)),time.monotonic()-st,flush=True)
factors={}
for gp in desired.values():
 selected=[]
 for k0 in supports[key(gp)]:
  for r in pool[k0]['Gaussian_factors']:
   if not nz(divrem(gp,r)[1]):selected.append(r);factors[key(r)]=r
 left=gp
 for r in selected:
  while deg(left)>=deg(r):
   q,rem=divrem(left,r)
   if nz(rem):break
   left=q
 assert deg(left)==0
print('ALL_GAUSSIAN_SOURCE_FACTOR_SUPPORTS_COMPLETE',len(factors),time.monotonic()-st,flush=True)
def reciprocal(a):
 d=deg(a);return monic((fmpq_poly([a[0][d-j]for j in range(d+1)]),fmpq_poly([a[1][d-j]for j in range(d+1)])))
star={key(r):r for f in factors.values()if deg(r:=reciprocal(f))>0};common={k0:r for k0,r in factors.items()if k0 in star};allowed={key(a)for a in[(fmpq_poly([0,1]),z),(fmpq_poly([-1,1]),z),(fmpq_poly([1,1]),z),r1,r2]};res={k0:r for k0,r in common.items()if k0 not in allowed}
print('GAUSSIAN_COMMON_AND_RESIDUAL',len(common),len(res),'degrees',sum(map(deg,res.values())),time.monotonic()-st,flush=True)
Path('work/5563_Zmi_native_Gaussian_localization.json').write_text(json.dumps({'status':'PASS_NATIVE_GAUSSIAN_LOCALIZATION_AND_COMPLETE_FACTOR_SUPPORTS','D_factors':[enc(r)for r in factors.values()],'D_degree':sum(map(deg,factors.values())),'common_factors':[enc(r)for r in common.values()],'residual_factors':[enc(r)for r in res.values()],'excluded_domain':[enc(r)for r in[r1,r2]],'seconds':time.monotonic()-st},indent=2)+'\n')
