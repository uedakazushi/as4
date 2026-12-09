"""Exact polynomials with only the final two parameter monomials inverted.

A space binds a lexicographic python-flint polynomial context. Compact variables
have nonnegative exponents; only the last two variables admit negative powers.
The unit inverse checks that its operand is a nonzero rational parameter monomial.
"""
from flint import fmpq_mpoly

class LaurentParameterPolynomialSpace:
 def __init__(self,context,compact_dimension):
  self.context=context;self.compact_dimension=compact_dimension;self.generators=context.gens()
  assert len(self.generators)==compact_dimension+2
  assert str(context.ordering())=='Ordering.lex'
  self.zero=self.element(context.constant(0));self.one=self.element(context.constant(1))
 def element(self,polynomial,xi_shift=0,eta_shift=0):return LaurentParameterPolynomial(self,polynomial,xi_shift,eta_shift)
 def from_record(self,record):
  assert isinstance(record['xi_shift'],int)and isinstance(record['eta_shift'],int)
  return self.element(fmpq_mpoly(record['polynomial'],self.context),record['xi_shift'],record['eta_shift'])
 def __call__(self,value):
  if isinstance(value,LaurentParameterPolynomial):assert value.space is self;return value
  return self.element(self.context.constant(value))

class LaurentParameterPolynomial:
 __slots__=('space','p','x','e','cache')
 def __init__(self,space,polynomial,xi_shift=0,eta_shift=0):
  self.space=space;self.cache=None
  if not polynomial:self.p=polynomial;self.x=self.e=0;return
  mon=polynomial.term_content().monoms()[0];a=int(mon[-2]);b=int(mon[-1]);g=space.generators
  self.p=polynomial if not(a or b)else polynomial//(g[-2]**a*g[-1]**b)
  self.x=int(xi_shift+a);self.e=int(eta_shift+b)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return self.space.element(-self.p,self.x,self.e)
 def __add__(self,other):
  other=self.space(other)
  if not self:return other
  if not other:return self
  a=min(self.x,other.x);b=min(self.e,other.e);g=self.space.generators
  p=self.p*g[-2]**(self.x-a)*g[-1]**(self.e-b)+other.p*g[-2]**(other.x-a)*g[-1]**(other.e-b)
  return self.space.element(p,a,b)
 __radd__=__add__
 def __sub__(self,other):return self+-self.space(other)
 def __rsub__(self,other):return self.space(other)+-self
 def __mul__(self,other):
  other=self.space(other);return self.space.element(self.p*other.p,self.x+other.x,self.e+other.e)
 __rmul__=__mul__
 def __eq__(self,other):return not(self-self.space(other))
 def groups(self):
  if self.cache is None:
   n=self.space.compact_dimension;dd={}
   for m,c in self.p.to_dict().items():dd.setdefault(m[:n],{})[(0,)*n+m[-2:]]=c
   self.cache={m:self.space.element(self.space.context.from_dict(co),self.x,self.e)for m,co in dd.items()}
  return self.cache
 def coefficient(self,monomial):
  if self.cache is not None:return self.cache.get(monomial,self.space.zero)
  if not self.p:return self.space.zero
  n=self.space.compact_dimension;low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2;prefix=self.p.monomial(middle)[:n]
   if prefix>monomial:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   m=self.p.monomial(low)
   if m[:n]!=monomial:break
   dd[(0,)*n+m[-2:]]=self.p.coefficient(low);low+=1
  return self.space.element(self.space.context.from_dict(dd),self.x,self.e)if dd else self.space.zero
 def unit(self):return bool(self.p)and len(self.p)==1 and self.p.monomial(0)==(0,)*(self.space.compact_dimension+2)
 def inverse_unit(self):
  assert self.unit();return self.space.element(self.space.context.constant(1/self.p.leading_coefficient()),-self.x,-self.e)
 def parameter_only(self):return all(not any(m[:self.space.compact_dimension])for m in self.p.to_dict())
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e}
