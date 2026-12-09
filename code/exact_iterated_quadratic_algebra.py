"""Explicit base-algebra coercion for iterated monic quadratic algebras.

The algebra can be a field, an etale product, or a dual-number algebra.
A nonzero element is not presumed invertible: division uses the original
recursive norm formula. Call full_norm to certify a unit down to QQ.
"""
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_gaussian_number_field import Elt,Wrapped
from flint import fmpq
class IteratedQuadraticAlgebra(NativeQuadraticFunctionField):
 def __call__(self,value):
  if isinstance(value,NativeQuadraticFraction) and value.F is not self:
   return NativeQuadraticFraction(self,self.base(value),self.base.zero)
  return super().__call__(value)
def full_norm(value):
 while isinstance(value,NativeQuadraticFraction):value=value.norm()
 if isinstance(value,Elt):return value.norm()
 return value
def encode(value,base):
 if isinstance(value,Elt):return list(map(str,base.K.vec(value.p)))
 return [encode(value.a,base),encode(value.b,base)]
def decode(value,algebra):
 if isinstance(algebra,Wrapped):return algebra(algebra.K.poly([fmpq(c) for c in value]))
 assert len(value)==2
 return NativeQuadraticFraction(algebra,decode(value[0],algebra.base),decode(value[1],algebra.base))
