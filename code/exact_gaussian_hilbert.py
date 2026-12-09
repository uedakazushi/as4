"""Exact imaginary quadratic coefficients via two flint rational functions.
Used by the higher-degree Hilbert obstructions; no numerical specialization.
"""
from exact_multivariate_hilbert import FractionField
import sympy as s
class ImaginaryQuadraticField:
 def __init__(self,variables,radicand):
  assert isinstance(radicand,int) and radicand<0
  self.radicand=radicand;self.root=s.sqrt(radicand)
  self.base=FractionField(variables);self.zero=Gaussian(self,self.base.zero,self.base.zero);self.one=Gaussian(self,self.base.one,self.base.zero)
 def __call__(self,v):
  if isinstance(v,Gaussian):assert v.K is self;return v
  return Gaussian(self,self.base(v),self.base.zero)
 def from_sympy(self,v):
  v=s.sympify(v);bar=v.xreplace({s.I:-s.I});a=s.cancel((v+bar)/2);b=s.cancel((v-bar)/(2*self.root))
  return Gaussian(self,self.base.from_sympy(a),self.base.from_sympy(b))
class GaussianField(ImaginaryQuadraticField):
 def __init__(self,variables):super().__init__(variables,-1)

class Gaussian:
 __slots__=('K','a','b')
 def __init__(self,K,a,b):self.K=K;self.a=a;self.b=b
 def __bool__(self):return bool(self.a) or bool(self.b)
 def __eq__(self,v):
  v=self.K(v);return self.a==v.a and self.b==v.b
 def __neg__(self):return Gaussian(self.K,-self.a,-self.b)
 def __add__(self,v):
  v=self.K(v);return Gaussian(self.K,self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __sub__(self,v):return self+-self.K(v)
 def __rsub__(self,v):return self.K(v)+-self
 def __mul__(self,v):
  v=self.K(v);return Gaussian(self.K,self.a*v.a+self.K.radicand*self.b*v.b,self.a*v.b+self.b*v.a)
 __rmul__=__mul__
 def __truediv__(self,v):
  v=self.K(v);n=v.a*v.a-self.K.radicand*v.b*v.b;return Gaussian(self.K,(self.a*v.a-self.K.radicand*self.b*v.b)/n,(self.b*v.a-self.a*v.b)/n)
 def __repr__(self):return str(self.a)+'+'+str(self.K.root)+'*'+str(self.b)
