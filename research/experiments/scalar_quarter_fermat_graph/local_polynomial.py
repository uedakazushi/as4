"""Exact QQ parameter polynomials with at most one parameter inverted."""
from functools import lru_cache
from flint import fmpq_mpoly_ctx
class LocalField:
 def __init__(self,parameters,unit_index=None):
  self.parameters=tuple(parameters);self.unit_index=unit_index;self.context=fmpq_mpoly_ctx.get(tuple(map(str,parameters)),ordering='lex');self.polynomial_zero=self.context.constant(0);self.polynomial_one=self.context.constant(1);self.unit_variable=self.context.gen(unit_index) if unit_index is not None else self.polynomial_one;self.zero=LocalPoly(self,self.polynomial_zero);self.one=LocalPoly(self,self.polynomial_one)
 @lru_cache(None)
 def power(self,n):return self.unit_variable**n
 def __call__(self,value):
  if isinstance(value,LocalPoly):assert value.K is self;return value
  return LocalPoly(self,self.context.constant(value))
class LocalPoly:
 __slots__=('K','num','den_power')
 def __init__(self,K,num,den_power=0):
  self.K=K
  if not num:self.num=K.polynomial_zero;self.den_power=0;return
  if den_power:
   assert K.unit_index is not None
   common=num.gcd(K.power(den_power));assert len(common)==1;k=common.monoms()[0][K.unit_index]
   if k:num=num//K.power(k);den_power-=k
  self.num=num;self.den_power=den_power
 @property
 def real(self):return self.num
 @property
 def imag(self):return self.K.polynomial_zero
 @property
 def den(self):return self.K.power(self.den_power)
 def __bool__(self):return bool(self.num)
 def __neg__(self):return LocalPoly(self.K,-self.num,self.den_power)
 def __add__(self,other):
  other=self.K(other);power=max(self.den_power,other.den_power);return LocalPoly(self.K,self.num*self.K.power(power-self.den_power)+other.num*self.K.power(power-other.den_power),power)
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __mul__(self,other):
  other=self.K(other);return LocalPoly(self.K,self.num*other.num,self.den_power+other.den_power)
 __rmul__=__mul__
 def __truediv__(self,other):
  other=self.K(other);assert len(other.num)==1
  mon,co=next(iter(other.num.to_dict().items()));assert all(not e or j==self.K.unit_index for j,e in enumerate(mon));k=mon[self.K.unit_index] if self.K.unit_index is not None else 0;power=self.den_power+k-other.den_power;num=self.num/co
  if power<0:num*=self.K.power(-power);power=0
  return LocalPoly(self.K,num,power)
 def __eq__(self,other):
  other=self.K(other);return self.num*other.den==other.num*self.den
