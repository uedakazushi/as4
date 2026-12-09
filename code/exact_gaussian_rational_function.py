"""Exact QQ(i)(u) arithmetic with native FLINT univariate polynomial gcds.

Elements are (real numerator + i*imaginary numerator)/common denominator.
No floating point, numerical specialization, or formal transcendental i is used.
"""
from flint import fmpq_poly,fmpq
import sympy as s

class GaussianRationalFunctionField:
 def __init__(self,variable):
  self.variable=variable;self.zero=GaussianFraction(self,fmpq_poly(),fmpq_poly(),fmpq_poly([1]),False);self.one=GaussianFraction(self,fmpq_poly([1]),fmpq_poly(),fmpq_poly([1]),False)
 def __call__(self,value):
  if isinstance(value,GaussianFraction):
   assert value.K is self
   return value
  if isinstance(value,(int,fmpq)):return GaussianFraction(self,fmpq_poly([value]),fmpq_poly(),fmpq_poly([1]),False)
  return self.from_sympy(value)
 def from_sympy(self,value):
  value=s.cancel(s.expand(value));num,den=value.as_numer_denom()
  def poly(expr):
   p=s.Poly(s.expand(expr),self.variable,domain=s.QQ_I);n=max(p.degree(),0)if p else 0;real=[fmpq(0)]*(n+1);imag=[fmpq(0)]*(n+1)
   for (j,),co in p.terms():
    a,b=s.expand(co).as_real_imag();a=s.Rational(a);b=s.Rational(b);real[j]=fmpq(int(a.p),int(a.q));imag[j]=fmpq(int(b.p),int(b.q))
   return fmpq_poly(real),fmpq_poly(imag)
  nr,ni=poly(num);dr,di=poly(den);return GaussianFraction(self,nr,ni,fmpq_poly([1]),False)/GaussianFraction(self,dr,di,fmpq_poly([1]),False)
 def to_sympy(self,value):
  value=self(value)
  def poly(p):return sum((s.Rational(int(co.numerator),int(co.denominator))*self.variable**j for j,co in enumerate(p.coeffs())),s.Integer(0))
  return s.cancel((poly(value.real)+s.I*poly(value.imag))/poly(value.den))

class GaussianFraction:
 __slots__=('K','real','imag','den')
 def __init__(self,K,real,imag,den,normalize=True):
  self.K=K
  if not den:raise ZeroDivisionError
  if not real and not imag:self.real=fmpq_poly();self.imag=fmpq_poly();self.den=fmpq_poly([1]);return
  if normalize:
   common=real.gcd(imag).gcd(den)
   if common.degree()>0:
    assert not real%common and not imag%common and not den%common
    real=real//common;imag=imag//common;den=den//common
   lc=den.leading_coefficient()
   if lc!=1:real=real/lc;imag=imag/lc;den=den/lc
  self.real=real;self.imag=imag;self.den=den
 def __bool__(self):return bool(self.real or self.imag)
 def __eq__(self,other):
  other=self.K(other);return self.real*other.den==other.real*self.den and self.imag*other.den==other.imag*self.den
 def __neg__(self):return GaussianFraction(self.K,-self.real,-self.imag,self.den,False)
 def __add__(self,other):
  other=self.K(other)
  if not self:return other
  if not other:return self
  if self.den==other.den:return GaussianFraction(self.K,self.real+other.real,self.imag+other.imag,self.den)
  g=self.den.gcd(other.den);a=self.den//g;b=other.den//g;return GaussianFraction(self.K,self.real*b+other.real*a,self.imag*b+other.imag*a,self.den*b)
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __rsub__(self,other):return self.K(other)+-self
 def __mul__(self,other):
  other=self.K(other)
  if not self or not other:return self.K.zero
  return GaussianFraction(self.K,self.real*other.real-self.imag*other.imag,self.real*other.imag+self.imag*other.real,self.den*other.den)
 __rmul__=__mul__
 def __truediv__(self,other):
  other=self.K(other)
  if not other:raise ZeroDivisionError
  if not self:return self.K.zero
  if not other.imag:return GaussianFraction(self.K,self.real*other.den,self.imag*other.den,self.den*other.real)
  if not other.real:return GaussianFraction(self.K,self.imag*other.den,-self.real*other.den,self.den*other.imag)
  return GaussianFraction(self.K,(self.real*other.real+self.imag*other.imag)*other.den,(self.imag*other.real-self.real*other.imag)*other.den,self.den*(other.real*other.real+other.imag*other.imag))
 def __rtruediv__(self,other):return self.K(other)/self
 def __pow__(self,n):
  n=int(n)
  if n<0:return(self.K.one/self)**(-n)
  out=self.K.one;base=self
  while n:
   if n&1:out*=base
   n//=2
   if n:base*=base
  return out
 def __repr__(self):return str(self.K.to_sympy(self))
