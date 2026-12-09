"""Exact finite coefficients on both A0 charts. Final original Pf replay remains necessary."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
start=time.monotonic();K=s.QQ.algebraic_field(s.sqrt(13),s.sqrt(37));tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);T0=tt*tt;assert T0*T0-25*T0+36==K.zero;PREC=12;data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text())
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
for chart in ['D1','mu1']:
 S=(T0-97)/180 if chart=='D1'else-2*(T0+12)/3;E=NativeQuadraticFunctionField(Adapter(),S);rr=E.generator;KL=series_class(E);ts=KL({0:E(tt),1:E.one});T=ts*ts;A=T*T-25*T+36;B=T*T-23*T+40;C=(T-1)*(T*T-20*T+28)
 if chart=='D1':
  mu0=tt*(29-17*T0)/1440;mus=KL(E(mu0))
  for iteration in range(4):mus=mus-(16*A*mus*mus+8*ts*B*mus+C)/(32*A*mus+8*ts*B)
  ds=KL(1);rs=(((T-4)**3/4-4*(T-4)*(T-8)*mus*mus)/B).sqrt(rr);Bvals={1:(E.one-rr)/4,2:E(-(T0-6)*(mu0+tt/4)),8:(E.one+3*rr)/8,9:E(mu0)}
 else:
  ds=KL()
  for iteration in range(4):ds=ds-(16*A+8*ts*B*ds+C*ds*ds)/(8*ts*B+2*C*ds)
  mus=1/ds;ell=(((T-4)**3*ds*ds/4-4*(T-4)*(T-8))/B).sqrt(rr);rs=ell/ds;Bvals={1:-rr/4,2:E(-(T0-6)),8:3*rr/8,9:E.one}
 print('A0_HOMOGENEOUS_B_BRANCH_SERIES',chart,'DVAL',ds.val(),'MUVAL',mus.val(),'RVAL',rs.val(),'SECONDS',time.monotonic()-start,flush=True)
 TS=s.Symbol('T');xs=s.Symbol('t');memo={}
 def ev(q):
  q=s.cancel(q);key=str(q)
  if key not in memo:
   num,den=q.as_numer_denom()
   def pp(poly):return sum((ts**int(m[0])*E(K.convert(c))for m,c in s.Poly(poly,xs,domain=s.QQ).terms()),KL())
   memo[key]=pp(num)/pp(den)
  return memo[key]
 def evaluate(label,old=False):
  coeff=data['old_coefficients'if old else'natural_coefficients'][label];odd=label in ['v0','v7','v5Z','v10Z'];parity=[1,0,1,0]if odd else[0,1,0,1];basis=[KL(1),mus,rs,mus*rs];return sum((ev(s.sympify(c,locals={'T':TS}).subs(TS,xs*xs)*xs**par)*bb for c,par,bb in zip(coeff,parity,basis)),KL())
 Fs={j:evaluate('v'+str(j),True).constant()for j in [0,4,7]};Gs={j:(ds*ds*evaluate('v'+str(j)+'Z')).constant()for j in [3,5,6,10]};ff=(ds**3*evaluate('Z3scaled')).constant();assert ff and ff.norm()and Gs[10].norm()
 def enc(co):return {'a':[str(a)for a in co.a.to_list()],'b':[str(a)for a in co.b.to_list()]}
 results.append({'chart':chart,'r_square':[str(a)for a in S.to_list()],'F':{str(j):enc(c)for j,c in Fs.items()},'G':{str(j):enc(c)for j,c in Gs.items()},'f':enc(ff),'B':{str(j):enc(c)for j,c in Bvals.items()}});Path('work/2471_binary_A0_exact_gauge_limits.json').write_text(json.dumps({'scope':'Exact finite Laurent/Newton constructed coefficients on D1 and mu1D0 charts; actualPf/ADnecessity/ASnotyetchecked.','basefield':'QQ(sqrt13,sqrt37), degree4, primitive sqrt13+sqrt37','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('A0_EXACT_GAUGE_COEFFICIENTS_FOUND',chart,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_A0_FINITE_GAUGE_COEFFICIENT_CONSTRUCTIONS_ONLY',time.monotonic()-start,flush=True)
