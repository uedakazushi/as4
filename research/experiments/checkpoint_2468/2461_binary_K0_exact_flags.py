"""Exact K0 Koszul flags from actual original tensors and independently verified finite points."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));limits=json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text());K=s.QQ.algebraic_field(s.I,s.sqrt(86),s.sqrt(114),s.sqrt(209));ii=K.from_sympy(s.I);tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);eta0=K.from_sympy((-33*s.sqrt(209)+378*s.I*s.sqrt(86))/625);delta=K.from_sympy((2*s.sqrt(114)+3*s.I*s.sqrt(209)*s.sqrt(86)/s.sqrt(114))/25);k4theta=K.from_sympy(s.sqrt(209)+s.I*s.sqrt(86));PREC=8
assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(86)+s.sqrt(114)+s.sqrt(209)))==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def dk(co):return sum((K.convert(s.Rational(c))*k4theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
def series_class(E):
 class L:
  def __init__(self,q=0):self.c={k:E(v)for k,v in q.items()if v and k<PREC}if isinstance(q,dict)else({0:E(q)}if q else{})
  def __bool__(self):return bool(self.c)
  def val(self):return min(self.c)if self.c else PREC
  def __neg__(self):return L({k:-v for k,v in self.c.items()})
  def __add__(self,o):
   o=o if isinstance(o,L)else L(o);d=dict(self.c)
   for k,v in o.c.items():d[k]=d.get(k,E.zero)+v
   return L(d)
  __radd__=__add__
  def __sub__(self,o):return self+-(o if isinstance(o,L)else L(o))
  def __rsub__(self,o):return L(o)+-self
  def __mul__(self,o):
   o=o if isinstance(o,L)else L(o);d={}
   for a,v in self.c.items():
    for b,w in o.c.items():
     if a+b<PREC:d[a+b]=d.get(a+b,E.zero)+v*w
   return L(d)
  __rmul__=__mul__
  def __truediv__(self,o):
   o=o if isinstance(o,L)else L(o);assert o;v=o.val();q={k-v:c for k,c in o.c.items()};iv=E.one/q[0];a={0:iv}
   for k in range(1,PREC+abs(v)+2):a[k]=-iv*sum((q.get(j,E.zero)*a.get(k-j,E.zero)for j in range(1,k+1)),E.zero)
   return self*L({k-v:c for k,c in a.items()})
  def __rtruediv__(self,o):return L(o)/self
  def __pow__(self,n):
   if n<0:return(1/self)**(-n)
   out=L(1);b=self
   while n:
    if n%2:out=out*b
    n//=2
    if n:b=b*b
   return out
  def sqrt(self,root):
   v=self.val();assert v%2==0;q={k-v:c for k,c in self.c.items()};assert root*root==q[0];a={0:root};iv=E.one/(2*root)
   for k in range(1,PREC+abs(v)+2):a[k]=(q.get(k,E.zero)-sum((a.get(j,E.zero)*a.get(k-j,E.zero)for j in range(1,k)),E.zero))*iv
   return L({k+v//2:c for k,c in a.items()})
  def constant(self):assert self.val()>=0;return self.c.get(0,E.zero)
 return L

results=[]
for record in [r for r in limits['results']if r['F_limits_all_removable']]:
 sign=record['eta_sign'];eta=sign*eta0;S=dk(record['r_square']);quad=record['r']=='quadratic_generator';E=NativeQuadraticFunctionField(Adapter(),S)if quad else Adapter();rr=E.generator if quad else K.from_sympy(s.sympify(record['r']));T=tt*tt;mu=(-tt*(T*T-23*T+40)+6*eta)/(4*(T*T-25*T+36));lam=-(T-6)*(mu+tt/4)
 def decode(co):return NativeQuadraticFraction(E,dk(co['a']),dk(co['b']))if quad else dk(co['a'])
 Fs={int(j):decode(c)for j,c in record['F_limits'].items()};Gs={int(j):decode(c)for j,c in record['G_values'].items()};ff=decode(record['f']);assert ff and(not quad or ff.norm())
 def param(co,gaussian=False):return E(sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(co,ns['t'],domain=s.QQ_I if gaussian else s.QQ).terms()),K.zero))
 N=[[param(c)for c in row]for row in ns['N']];KA=ns['CubicAlgebra'](E,ff);z=KA.generator;zinv=z**2*KA(E.one/ff);v=[KA.zero]*12;Bv={1:(E.one-rr)/4,2:E(lam),8:(E.one+3*rr)/8,9:E(mu)}
 for j,c in Bv.items():v[j]=KA(c)
 for j,c in Fs.items():v[j]=z*KA(c)
 for j,c in Gs.items():v[j]=zinv*KA(c)
 v[11]=z;CC=[[KA.zero]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);CC[j][i]=-CC[i][j]
 frame=[[(j,param(co,True))for j,co in enumerate(row)if co]for row in ns['frame'].tolist()];weights=[0,-1,2,1];wd=[]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frame[row]for j,b in frame[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);ww=ww*(z**exponent if exponent>=0 else zinv**(-exponent));assert not ww.co[1]and not ww.co[2];wd.append(ww.co[0])
 print('K0_EXACT_ORIGINAL_CUBIC_W_DESCENT_BUILT',sign,'SECONDS',time.monotonic()-start,flush=True)
 KL=series_class(E);ts=KL({0:E(tt),1:E.one});Ts=ts*ts;As=Ts*Ts-25*Ts+36;Bs=Ts*Ts-23*Ts+40;etas=((Ts-4)*(4*Ts-7)).sqrt(E(eta));mus=(-ts*Bs+6*etas)/(4*As);rs=((Ts-4)*(Ts*Ts-8*Ts+10+4*ts*(Ts-8)*mus)/(2*As)).sqrt(rr);ds=(Ts-4).sqrt(E(delta));memo={};powers={0:KL(1)}
 def power(e):
  if e not in powers:powers[e]=ts**e
  return powers[e]
 def poly(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in memo:memo[key]=sum((power(e)*E(K.convert(s.Rational(c)))for e,c in key),KL())
  return memo[key]
 def eb(co):return(poly(co['real'])+poly(co['imag'])*E(ii))/poly(co['den'])
 def e4(co):
  a,b,c,d=map(eb,co);return a+b*etas+(c+d*etas)*rs
 def e8(co):return e4(co[:4])+e4(co[4:])*ds
 bb=e8(pd['point_quadratic']['b']);cc=e8(pd['point_quadratic']['c']);DD=bb*bb-4*cc;D0=DD.constant();assert D0 and(not quad or D0.norm());Q=NativeQuadraticFunctionField(E,D0);QL=series_class(Q)
 def liftQ(co):return NativeQuadraticFraction(Q,co,E.zero)
 def liftSeries(co):return QL({e:liftQ(c)for e,c in co.c.items()})
 theta=liftSeries(DD).sqrt(Q.generator)
 def e16(co):return(liftSeries(e8(co[0]))+theta*liftSeries(e8(co[1]))).constant()
 points=[[e16(co)for co in row]for row in pd['points']];wq=list(map(liftQ,wd));assert points[:2]==[[Q.zero,Q.one,liftQ(ff*E((-tt+delta)/2)),Q.zero],[Q.zero,Q.one,liftQ(ff*E((-tt-delta)/2)),Q.zero]]
 def encE(co):return [[str(a)for a in co.a.to_list()],[str(a)for a in co.b.to_list()]]if quad else[[str(a)for a in co.to_list()]]
 def encQ(co):return[encE(co.a),encE(co.b)]
 saved={'eta_sign':sign,'quadratic_r':quad,'D0':encE(D0),'points':[[encQ(co)for co in row]for row in points],'wd':[encE(co)for co in wd]};Path('work/2461_K0_exact_points_'+str(sign)+'.json').write_text(json.dumps(saved,separators=(',',':'))+'\n');print('K0_EXACT_CANDIDATE_POINT_COORDINATES_BUILT',sign,'SECONDS',time.monotonic()-start,flush=True)
 embedding=None
 for prime in [2081]+list(s.primerange(2082,50000)):
  if prime%8!=1:continue
  roots=[s.sqrt_mod(rad,prime,all_roots=True)for rad in [-1,86,114,209]]
  if any(not root for root in roots):continue
  im,m86,m114,m209=map(lambda root:int(root[0]),roots);kk=im+m86+m114+m209
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   if quad:
    roots=s.sqrt_mod(sampleK(S),prime,all_roots=True)
    if len(roots)!=2:continue
    rm=int(roots[0])
   else:rm=0
   def sampleE(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime if quad else sampleK(co)
   roots=s.sqrt_mod(sampleE(D0),prime,all_roots=True)
   if len(roots)!=2:continue
   tm=int(roots[0])
   for co in wd:sampleE(co)
   for row in points:
    for co in row:sampleE(co.a);sampleE(co.b)
  except(ValueError,ZeroDivisionError):continue
  embedding=[int(prime),im,m86,m114,m209,kk,rm,tm];break
 assert embedding
 def sample(co):return(sampleE(co.a)+tm*sampleE(co.b))%prime
 relations=[[wq[16*i+j]for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),Q.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),Q.zero)for k in range(6)),('ActualClosedPointEdge',sign,j)
  assert nmod_mat([[sample(co)for co in row]for row in MM],prime).rank()==3
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 def unit(nn):assert nn and(not quad or nn.norm())
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn and(not quad or nn.norm())for nn in norms)
 saved.update(status='PASS',embedding=embedding,filtration=fil,verified_nonzero_norms=197);results.append(saved);Path('work/2461_binary_K0_exact_flags.json.gz').write_bytes(gzip.compress(json.dumps({'scope':'ExactoriginalK0Wandactualpoint/colonidentities; finiteLaurentjetsconstructcoordinatesonly. Goodgaugerepresentatives; fullJcoverspolepartner.','status':'PARTIAL'if len(results)<2 else'PASS','cases':results,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0));print('PASS EXACT_K0_FULL_FINITE_KOSZUL_FLAG',sign,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_K0_EXACT_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
