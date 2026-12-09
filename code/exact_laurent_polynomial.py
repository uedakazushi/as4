"""Exact real parameter polynomials localized at explicitly specified coordinate monomials.

Division is allowed only by those declared units; arbitrary parameter factors
are never inverted. Independent Gaussian fraction comparisons are performed
by the calling Pfaffian residue verifier.
"""
from functools import lru_cache
from flint import fmpq_mpoly_ctx
class LocalField:
 def __init__(self,parameters,unit_indices=()):
  self.parameters=tuple(parameters);self.allowed=set(unit_indices);self.context=fmpq_mpoly_ctx.get(tuple(map(str,parameters)),ordering='lex');self.polynomial_zero=self.context.constant(0);self.polynomial_one=self.context.constant(1);self.zero_exp=(0,)*len(parameters);self.zero=LocalPoly(self,self.polynomial_zero);self.one=LocalPoly(self,self.polynomial_one)
 @lru_cache(None)
 def power(self,exponents):return self.context.from_dict({tuple(exponents):1})
 def __call__(self,value):
  if isinstance(value,LocalPoly):assert value.K is self;return value
  return LocalPoly(self,self.context.constant(value))
class LocalPoly:
 __slots__=('K','num','den_exp')
 def __init__(self,K,num,den_exp=0):
  den_exp=K.zero_exp if den_exp==0 else tuple(den_exp)
  assert all(not e or j in K.allowed for j,e in enumerate(den_exp))
  self.K=K
  if not num:self.num=K.polynomial_zero;self.den_exp=K.zero_exp;return
  if any(den_exp):
   common=num.gcd(K.power(den_exp));assert len(common)==1;mon=common.monoms()[0]
   if any(mon):num=num//K.power(mon);den_exp=tuple(a-b for a,b in zip(den_exp,mon))
  self.num=num;self.den_exp=den_exp
 @property
 def real(self):return self.num
 @property
 def imag(self):return self.K.polynomial_zero
 @property
 def den(self):return self.K.power(self.den_exp)
 def __bool__(self):return bool(self.num)
 def __neg__(self):return LocalPoly(self.K,-self.num,self.den_exp)
 def __add__(self,other):
  other=self.K(other);dd=tuple(max(a,b) for a,b in zip(self.den_exp,other.den_exp));aa=tuple(a-b for a,b in zip(dd,self.den_exp));bb=tuple(a-b for a,b in zip(dd,other.den_exp));return LocalPoly(self.K,self.num*self.K.power(aa)+other.num*self.K.power(bb),dd)
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __mul__(self,other):
  other=self.K(other);return LocalPoly(self.K,self.num*other.num,tuple(a+b for a,b in zip(self.den_exp,other.den_exp)))
 __rmul__=__mul__
 def __truediv__(self,other):
  other=self.K(other);assert len(other.num)==1;mon,co=next(iter(other.num.to_dict().items()));assert all(not e or j in self.K.allowed for j,e in enumerate(mon));dd=tuple(a+b-c for a,b,c in zip(self.den_exp,mon,other.den_exp));extra=tuple(max(-e,0) for e in dd);dd=tuple(max(e,0) for e in dd);return LocalPoly(self.K,(self.num/co)*self.K.power(extra),dd)
 def __eq__(self,other):
  other=self.K(other);return self.num*other.den==other.num*self.den
