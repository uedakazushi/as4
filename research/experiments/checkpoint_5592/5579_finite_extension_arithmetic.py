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
