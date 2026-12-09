from flint import fmpq_poly,fmpq
P0=fmpq_poly([]);P1=fmpq_poly([1]);X=fmpq_poly([0,1]);FACTORS=[X,X-1,X+1]
def exact(a,b):q,r=divmod(a,b);assert not r;return q
class RF:
 __slots__=('n','d','_unit')
 def __init__(self,n,d=None,reduced=False):
  self._unit=None;d=P1 if d is None else d;assert d
  if not n:self.n=P0;self.d=P1;return
  if d.degree()==0:self.n=n/d[0];self.d=P1;return
  if not reduced:g=n.gcd(d);n=exact(n,g);d=exact(d,g)
  lc=d.leading_coefficient();self.n=n/lc;self.d=d/lc
 def __bool__(self):return bool(self.n)
 def mul(self,b):
  if not self.n or not b.n:return ZERO
  if self.d==P1 and b.d==P1:return RF(self.n*b.n)
  g1=self.n.gcd(b.d);g2=b.n.gcd(self.d);return RF(exact(self.n,g1)*exact(b.n,g2),exact(self.d,g2)*exact(b.d,g1),True)
 def add(self,b,minus=False):
  if not b.n:return self
  if not self.n:return RF(-b.n if minus else b.n,b.d,True)
  if self.d==b.d:return RF(self.n-b.n if minus else self.n+b.n,self.d)
  g=self.d.gcd(b.d);a=exact(self.d,g);bb=exact(b.d,g);n=self.n*bb+(-b.n if minus else b.n)*a
  if not n:return ZERO
  h=n.gcd(g);return RF(exact(n,h),a*exact(b.d,h),True)
 def unit(self):
  if self._unit is not None:return self._unit
  if not self.n:self._unit=False;return False
  p=self.n
  for F,z in zip(FACTORS,[0,1,-1]):
   while p.degree()>0 and p(z)==0:p=exact(p,F)
  self._unit=p.degree()==0;return self._unit
 def invunit(self):assert self.unit();return RF(self.d,self.n,True)
 def record(self):return {'n':[str(c)for c in self.n],'d':[str(c)for c in self.d]}
ZERO=RF(P0);ONE=RF(P1)
def decode(r):return RF(fmpq_poly([fmpq(c)for c in r['n']]),fmpq_poly([fmpq(c)for c in r['d']]),True)
def polynomial_coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=c
 out={}
 for m,co in dd.items():
  v=[fmpq(0)]*(max(co)+1)
  for i,c in co.items():v[i]=c
  out[m]=RF(fmpq_poly(v))
 return out
