"""Finite split fibers; norms include ALL Gaussian and quadratic embeddings."""
class Product:
 def __init__(self,p,n):
  self.p=p;self.n=n;self.zero=Elt(self,(0,)*n);self.one=Elt(self,(1,)*n)
 def __call__(self,v):
  if isinstance(v,Elt):assert v.F is self;return v
  return Elt(self,(int(v)%self.p,)*self.n)
 def vec(self,v):return Elt(self,tuple(int(a)%self.p for a in v))
class Elt:
 __slots__=('F','v')
 def __init__(self,F,v):assert len(v)==F.n;self.F=F;self.v=v
 def __bool__(self):return any(self.v)
 def __eq__(self,o):return self.v==self.F(o).v
 def __neg__(self):return Elt(self.F,tuple(-a%self.F.p for a in self.v))
 def __add__(self,o):
  o=self.F(o);p=self.F.p;return Elt(self.F,tuple((a+b)%p for a,b in zip(self.v,o.v)))
 __radd__=__add__
 def __sub__(self,o):return self+-self.F(o)
 def __rsub__(self,o):return self.F(o)+-self
 def __mul__(self,o):
  o=self.F(o);p=self.F.p;return Elt(self.F,tuple(a*b%p for a,b in zip(self.v,o.v)))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=self.F(o)
  if not all(o.v):raise ZeroDivisionError('nonunit in split fiber')
  p=self.F.p;return Elt(self.F,tuple(a*pow(b,-1,p)%p for a,b in zip(self.v,o.v)))
 def __rtruediv__(self,o):return self.F(o)/self
 def __pow__(self,n):
  assert n>=0;return Elt(self.F,tuple(pow(a,n,self.F.p) for a in self.v))
 def norm(self):
  v=1
  for a in self.v:v=v*a%self.F.p
  return v
