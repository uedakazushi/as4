"""Exact QQ(i)[T]/h arithmetic and certified change of primitive element.

The caller proves h irreducible over QQ(i). QQ regular representations
verify inverses; primitive changes include a full invertible QQ Krylov basis.
"""
import functools
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
CTX=fmpq_mpoly_ctx.get(('tt','ii'),ordering='lex');tt,ii=CTX.gens();Z=CTX.constant(0);O=CTX.constant(1)
class Field:
 def __init__(self,coeff):
  self.m=len(coeff)-1;self.d=2*self.m;self.h=sum(((fmpq(a)+fmpq(b)*ii)*tt**k for k,(a,b) in enumerate(coeff)),Z);self.imod=ii*ii+1
 def norm(self,a):return (a%self.h)%self.imod
 def mul(self,a,b):return self.norm(a*b)
 def vec(self,a):
  v=[fmpq(0)]*self.d
  for (a,b),c in a.to_dict().items():assert a<self.m and b<2;v[a+self.m*b]=c
  return v
 def poly(self,v):return sum((c*tt**(j%self.m)*ii**(j//self.m) for j,c in enumerate(v) if c),Z)
 def regular(self,a):return fmpq_mat([self.vec(self.mul(a,tt**(j%self.m)*ii**(j//self.m))) for j in range(self.d)]).transpose()
 def eval(self,coeff,u):
  v=Z
  for c in reversed(coeff):v=self.mul(v,u)+fmpq(c)
  return v

def simplify(rec,fac):
 K=Field(fac['coefficients']);W=[K.eval(p,tt) for p in rec['W_coordinates']];best=None
 for label,u in [('W4',W[4]),('W3',W[3]),('W0',W[0]),('W3+W4',W[3]+W[4]),('T',tt)]:
  powers=[O]
  for j in range(1,K.m+1):powers.append(K.mul(powers[-1],u))
  A=fmpq_mat([K.vec(K.mul(p,phase)) for phase in [O,ii] for p in powers[:-1]]).transpose()
  if A.rank()!=K.d:continue
  B=fmpq_mat([K.vec(p) for p in [powers[-1]]+W+[tt]]).transpose();X=A.solve(B,algorithm='dixon');assert A*X==B
  coeff=[[-X[k,0],-X[k+K.m,0]] for k in range(K.m)]+[[fmpq(1),fmpq(0)]]
  bit=sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for row in coeff for c in row)+sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for c in X.entries())
  if best is None or bit<best[0]:best=(bit,label,coeff,X)
 bit,label,coeff,X=best;F=Field(coeff);newW=[F.poly([X[k,j] for k in range(F.d)]) for j in range(1,9)]
 return F,newW,{'primitive':label,'coefficient_complexity':bit,'polynomial':[[str(c) for c in row]for row in coeff],'W_coordinates':[[str(c) for c in F.vec(w)]for w in newW]}

class Elt:
 def __init__(self,F,p):self.F=F;self.p=p
 def __bool__(self):return bool(self.p)
 def __eq__(self,b):return self.p==self.F(b).p
 def __neg__(self):return Elt(self.F,-self.p)
 def __add__(self,b):return Elt(self.F,self.p+self.F(b).p)
 __radd__=__add__
 def __sub__(self,b):return self+-self.F(b)
 def __rsub__(self,b):return self.F(b)+-self
 def __mul__(self,b):return Elt(self.F,self.F.K.mul(self.p,self.F(b).p))
 __rmul__=__mul__
 def __truediv__(self,b):return self*self.F.inverse(self.F(b))
 def __rtruediv__(self,b):return self.F(b)/self
 def __pow__(self,n):
  if n<0:return (self.F.one/self)**(-n)
  r=self.F.one;a=self
  while n:
   if n&1:r=r*a
   n//=2
   if n:a=a*a
  return r
 def norm(self):return self.F.K.regular(self.p).det()
 def __repr__(self):return str(self.p)
class Wrapped:
 def __init__(self,K):self.K=K;self.zero=Elt(self,Z);self.one=Elt(self,O);self.cache={}
 def __call__(self,a):
  if isinstance(a,Elt):assert a.F is self;return a
  return Elt(self,self.K.norm(a if isinstance(a,fmpq_mpoly) else CTX.constant(fmpq(a))))
 def inverse(self,a):
  assert a
  key=tuple(self.K.vec(a.p))
  if key not in self.cache:
   A=self.K.regular(a.p);rhs=fmpq_mat([[1] if j==0 else [0] for j in range(self.K.d)]);p=self.K.poly(A.solve(rhs).entries());assert self.K.mul(p,a.p)==O;self.cache[key]=Elt(self,p)
  return self.cache[key]
