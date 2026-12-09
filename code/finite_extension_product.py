"""Complete products over finite extensions for positive unit certificates.

FiniteElement supplies an explicit zero predicate: python-flint 0.9 native
fq_default scalars otherwise have a truth value of True even at zero.
Product norms multiply EVERY caller-enumerated embedding and assert that
the complete product lies in the prime field, before returning its value.
"""
from flint import fq_default
class FiniteExtension:
 def __init__(self,ctx):self.ctx=ctx
 def __call__(self,v):
  if isinstance(v,FiniteElement):assert v.F is self;return v
  return FiniteElement(self,v if isinstance(v,fq_default)else self.ctx(v))
 def zero(self):return self(0)
 def one(self):return self(1)
 def modulus(self):return self.ctx.modulus()
class FiniteElement:
 __slots__=('F','v')
 def __init__(self,F,v):self.F,self.v=F,v
 def __bool__(self):return self.v!=0
 def __eq__(self,v):return self.v==self.F(v).v
 def __neg__(self):return self.F(-self.v)
 def __add__(self,v):return self.F(self.v+self.F(v).v)
 __radd__=__add__
 def __sub__(self,v):return self.F(self.v-self.F(v).v)
 def __rsub__(self,v):return self.F(v)-self
 def __mul__(self,v):return self.F(self.v*self.F(v).v)
 __rmul__=__mul__
 def __truediv__(self,v):return self.F(self.v/self.F(v).v)
 def __rtruediv__(self,v):return self.F(v)/self
 def __pow__(self,n):return self.F(self.v**n)
 def sqrt(self):return self.F(self.v.sqrt())
 def to_list(self):return self.v.to_list()
 def __repr__(self):return str(self.v)

class Product:
 def __init__(self,F,p,n):self.F,self.p,self.n=F,p,n;self.zero=Elt(self,(F.zero(),)*n);self.one=Elt(self,(F.one(),)*n)
 def __call__(self,v):
  if isinstance(v,Elt):assert v.B is self;return v
  return Elt(self,(self.F(v),)*self.n)
 def vec(self,v):return Elt(self,tuple(self.F(a)for a in v))
class Elt:
 __slots__=('B','v')
 def __init__(self,B,v):assert len(v)==B.n;self.B,self.v=B,v
 def __bool__(self):return any(self.v)
 def __eq__(self,v):return self.v==self.B(v).v
 def __neg__(self):return Elt(self.B,tuple(-a for a in self.v))
 def __add__(self,v):v=self.B(v);return Elt(self.B,tuple(a+b for a,b in zip(self.v,v.v)))
 __radd__=__add__
 def __sub__(self,v):return self+-self.B(v)
 def __rsub__(self,v):return self.B(v)+-self
 def __mul__(self,v):v=self.B(v);return Elt(self.B,tuple(a*b for a,b in zip(self.v,v.v)))
 __rmul__=__mul__
 def __truediv__(self,v):v=self.B(v);return Elt(self.B,tuple(a/b for a,b in zip(self.v,v.v)))
 def __rtruediv__(self,v):return self.B(v)/self
 def __pow__(self,n):return Elt(self.B,tuple(a**n for a in self.v))
 def norm(self):
  r=self.B.F.one()
  for a in self.v:r*=a
  co=list(map(int,r.to_list()));assert all(v==0 for v in co[1:]),('COMPLETE_PRODUCT_NOT_IN_FP',co)
  return co[0]
