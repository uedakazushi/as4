"""Exact closed M0 finite flags; Laurent arithmetic only constructs candidate point coordinates."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(5));ii=K.from_sympy(s.I);tt=K.from_sympy((s.sqrt(10)+s.I*s.sqrt(2))/2);delta=K.from_sympy((s.sqrt(2)+s.I*s.sqrt(10))/2);eta0=K.from_sympy(s.sqrt(10)*(5-7*s.I*s.sqrt(5))/10);T=tt*tt;assert T*T-4*T+9==K.zero and delta*delta==T-4;PREC=8
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)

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
for sign,rr in [(1,K.from_sympy((1+4*s.I*s.sqrt(5))/27)),(-1,K.from_sympy(2*s.sqrt(10)/15-s.I*s.sqrt(2)/3))]:
 eta=sign*eta0;A=T*T-25*T+36;B=T*T-23*T+40;mu=(-tt*B+6*eta)/(4*A);S=(T-4)*(T*T-8*T+10+4*tt*(T-8)*mu)/(2*A);assert rr*rr==S;KL=series_class(Adapter());ts=KL({0:tt,1:K.one});Ts=ts*ts;As=Ts*Ts-25*Ts+36;Bs=Ts*Ts-23*Ts+40;etas=((Ts-4)*(4*Ts-7)).sqrt(eta);mus=(-ts*Bs+6*etas)/(4*As);rs=((Ts-4)*(Ts*Ts-8*Ts+10+4*ts*(Ts-8)*mus)/(2*As)).sqrt(rr);ds=(Ts-4).sqrt(delta);memo={};powers={0:KL(1)}
 def power(e):
  if e not in powers:powers[e]=ts**e
  return powers[e]
 def poly(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in memo:memo[key]=sum((power(e)*K.convert(s.Rational(c))for e,c in key),KL())
  return memo[key]
 def eb(co):return(poly(co['real'])+ii*poly(co['imag']))/poly(co['den'])
 def e4(co):
  a,b,c,d=map(eb,co);return a+etas*b+rs*(c+etas*d)
 def e8(co):return e4(co[:4])+ds*e4(co[4:])
 bb=e8(pd['point_quadratic']['b']);cc=e8(pd['point_quadratic']['c']);DD=bb*bb-4*cc;D0=DD.constant();assert D0;F=NativeQuadraticFunctionField(Adapter(),D0);QL=series_class(F)
 def lift(co):return QL({e:F(c)for e,c in co.c.items()})
 theta=lift(DD).sqrt(F.generator)
 def e16(co):return(lift(e8(co[0]))+theta*lift(e8(co[1]))).constant()
 points=[[e16(co)for co in row]for row in pd['points']]
 # All subsequent arithmetic is exact in K[theta]/(theta²-D0), independent of series truncation.
 pmemo={}
 def pconstant(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in pmemo:pmemo[key]=sum((K.convert(s.Rational(c))*tt**e for e,c in key),K.zero)
  return pmemo[key]
 def bconstant(co):
  def raw(q):return[(int(m[0]),str(c))for m,c in q.to_dict().items()]
  den=pconstant(raw(co.den));assert den;return(pconstant(raw(co.real))+ii*pconstant(raw(co.imag)))/den
 def hconstant(co):return bconstant(co.a)+eta*bconstant(co.b)
 def fconstant(co):return hconstant(co.a)+rr*hconstant(co.b)
 wd=list(map(fconstant,ns['descended']));ff=fconstant(ns['f']);assert ff and fconstant(ns['mu'])==mu
 print('M0_CANDIDATE_POINTS_BUILT',sign,'PREC',PREC,'SECONDS',time.monotonic()-start,flush=True)
 Path('work/2441_M0_candidate_points_'+str(sign)+'.json').write_text(json.dumps({'D0':[str(a)for a in D0.to_list()],'points':[[[[str(a)for a in co.a.to_list()],[str(a)for a in co.b.to_list()]]for co in row]for row in points]},indent=2)+'\n')
 assert points[:2]==[[F.zero,F.one,F(ff*(-tt+delta)/2),F.zero],[F.zero,F.one,F(ff*(-tt-delta)/2),F.zero]]
 # K primitive element is checked explicitly for the pivot embedding.
 assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)+s.sqrt(5)))==0
 embedding=None
 for n in range(1000,6000):
  prime=40*n+1
  if not s.isprime(prime):continue
  ims=s.sqrt_mod(-1,prime,all_roots=True);m2s=s.sqrt_mod(2,prime,all_roots=True);m5s=s.sqrt_mod(5,prime,all_roots=True)
  if not ims or not m2s or not m5s:continue
  im,m2,m5=map(int,[ims[0],m2s[0],m5s[0]]);kk=im+m2+m5
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   roots=s.sqrt_mod(sampleK(D0),prime,all_roots=True)
   if len(roots)!=2:continue
   tm=int(roots[0])
   for co in wd:sampleK(co)
   for row in points:
    for co in row:sampleK(co.a);sampleK(co.b)
  except(ValueError,ZeroDivisionError):continue
  embedding=[prime,im,m2,m5,kk,tm];break
 assert embedding
 def sample(co):return(sampleK(co.a)+tm*sampleK(co.b))%prime
 relations=[[F(wd[16*i+j])for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),F.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),F.zero)for k in range(6)),('ActualClosedPointEdge',sign,j)
  EE,rank=nmod_mat([[sample(co)for co in row]for row in MM],prime).rref();assert rank==3
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};fil=certify(wd,F,sample,prime,spaces,points,table,int(pd['full']),unit_callback=lambda nn:None);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(norms)
 def encode(co):return[[str(a)for a in co.a.to_list()],[str(a)for a in co.b.to_list()]]
 results.append({'status':'PASS','eta_sign':sign,'r':str(K.to_sympy(rr)),'points':[[encode(co)for co in row]for row in points],'auxiliary_square':str(K.to_sympy(D0)),'auxiliary_square_K_coefficients':[str(a)for a in D0.to_list()],'filtration':fil,'verified_nonzero_norms':197,'embedding':embedding});Path('work/2441_binary_M0_exact_flags.json').write_text(json.dumps({'scope':'ExactclosedM0flags usingexactcandidatepointsfoundbyLaurentjets. Everyactualoriginalmap/colonidentitycheckedindependentlyoftruncation. Wholecoverpending.','field':'QQ(i,sqrt2,sqrt5),degree8','results':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS EXACT_M0_FINITE_FLAG',sign,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_EXACT_M0_FINITE_FLAGS',time.monotonic()-start,flush=True)
