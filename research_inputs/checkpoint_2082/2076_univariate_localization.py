"""Exact QQ[u,1/(u(u+1)(u+2))], with no general polynomial gcds."""
from flint import fmpq_poly,fmpq
from functools import lru_cache
FACTORS=tuple(fmpq_poly([j,1]) for j in range(3))
@lru_cache(None)
def power(j,e):return FACTORS[j]**e
@lru_cache(maxsize=50000)
def unit_info(coeffs):
 p=fmpq_poly(list(coeffs));ex=[]
 if not p:return None
 for j in range(3):
  n=0
  if p.degree()>0 and p(-j)==0:
   common=p.gcd(power(j,p.degree()));n=common.degree();p=p//common
  ex.append(n)
 return (p[0],tuple(ex)) if p.degree()==0 else None
class NonUnit(Exception):pass
class L:
 __slots__=('n','d')
 def __init__(self,n=0,d=(0,0,0)):
  if isinstance(n,L):self.n=n.n;self.d=n.d;return
  n=n if isinstance(n,fmpq_poly) else fmpq_poly(n if isinstance(n,(tuple,list)) else [n]);d=list(d)
  if not n:self.n=fmpq_poly([]);self.d=(0,0,0);return
  for j in range(3):
   if d[j]<0:n=n*power(j,-d[j]);d[j]=0
   if d[j] and n(-j)==0:
    common=n.gcd(power(j,d[j]));n=n//common;d[j]-=common.degree()
  self.n=n;self.d=tuple(d)
 def __bool__(self):return bool(self.n)
 def __neg__(self):return L(-self.n,self.d)
 def __add__(self,o):
  o=L(o)
  if not self:return o
  if not o:return self
  dd=tuple(max(a,b) for a,b in zip(self.d,o.d));a=self.n;b=o.n
  for j in range(3):
   if dd[j]>self.d[j]:a=a*power(j,dd[j]-self.d[j])
   if dd[j]>o.d[j]:b=b*power(j,dd[j]-o.d[j])
  return L(a+b,dd)
 __radd__=__add__
 def __sub__(self,o):return self+-L(o)
 def __rsub__(self,o):return L(o)+-self
 def __mul__(self,o):
  o=L(o)
  if not self or not o:return ZERO
  return L(self.n*o.n,tuple(a+b for a,b in zip(self.d,o.d)))
 __rmul__=__mul__
 def unit(self):return unit_info(tuple(self.n))
 def inverse(self):
  info=self.unit()
  if info is None:raise NonUnit(str(self.n))
  c,ex=info;return L(1/c,tuple(a-b for a,b in zip(ex,self.d)))
 def __truediv__(self,o):return self*L(o).inverse()
 def __rtruediv__(self,o):return L(o)*self.inverse()
 def __eq__(self,o):
  o=L(o);return self.n==o.n and self.d==o.d
 def __pow__(self,e):
  if e<0:return self.inverse()**(-e)
  out=ONE;aa=self
  while e:
   if e&1:out=out*aa
   e//=2
   if e:aa=aa*aa
  return out
 def denominator(self):
  out=fmpq_poly([1])
  for j,e in enumerate(self.d):out=out*power(j,e)
  return out
 def __repr__(self):return str(self.n)+' / '+str(self.d)
ZERO=L(0);ONE=L(1)
def controls():
 import sympy as s
 u=s.Symbol('u')
 def expr(v):
  num=sum(s.Rational(int(c.numerator),int(c.denominator))*u**j for j,c in enumerate(v.n));den=s.prod((u+j)**e for j,e in enumerate(v.d));return num/den
 samples=[L([1,2,1],(1,2,0)),L([0,1],(2,1,0)),L([2,3,1],(0,1,2)),L([3,-2,5],(1,0,1)),L(0),L(2),L([0,0,1],(1,2,3))]
 count=0
 for a in samples:
  for b in samples:
   assert s.cancel(expr(a+b)-expr(a)-expr(b))==0
   assert s.cancel(expr(a*b)-expr(a)*expr(b))==0;count+=2
   if b.unit():assert s.cancel(expr(a/b)-expr(a)/expr(b))==0;count+=1
 try:L([-3,1]).inverse()
 except NonUnit:pass
 else:raise AssertionError('Nonunitinverseaccepted')
 assert L([0,1],(0,1,0))+L(1,(0,1,0))==ONE
 print('LOCALIZED_UNIVARIATE_ARITHMETIC_CONTROLS_PASS',count,flush=True)
 return count
if __name__=='__main__':controls()
