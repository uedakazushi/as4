"""Exact polynomial operations over QQ[q]/(q²+34q+1), with FLINT QQ coefficients."""
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
class QuadraticCoefficientPolynomials:
 def __init__(self,names):
  self.ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='degrevlex');self.raw=fmpq_mpoly_ctx.get(('qq',)+tuple(names),ordering='degrevlex');self.z=self.ctx.constant(0);self.o=self.ctx.constant(1);self.zero=(self.z,self.z);self.one=(self.o,self.z)
 def add(self,a,b):return(a[0]+b[0],a[1]+b[1])
 def sub(self,a,b):return(a[0]-b[0],a[1]-b[1])
 def mul(self,a,b):
  bd=a[1]*b[1];return(a[0]*b[0]-bd,a[0]*b[1]+a[1]*b[0]-34*bd)
 def smul(self,a,c):return(c[0]*a[0]-c[1]*a[1],c[1]*a[0]+(c[0]-34*c[1])*a[1])
 def invert_coefficient(self,c):
  a,b=map(fmpq,c);d=a*a-34*a*b+b*b;assert d;return((a-34*b)/d,-b/d)
 def qpower(self,e):
  v=(fmpq(0),fmpq(1))if e>=0 else(fmpq(-34),fmpq(-1));r=(fmpq(1),fmpq(0))
  for _ in range(abs(e)):
   a,b=r;c,d=v;r=(a*c-b*d,a*d+b*c-34*b*d)
  return r
 def mon(self,m,c=1):return self.ctx.from_dict({tuple(m):fmpq(c)})
 def mshift(self,a,m):
  mm=self.mon(m);return(a[0]*mm,a[1]*mm)
 def leading(self,a):
  candidates=[next(v.terms())[0]for v in a if v];assert candidates;m=max(candidates,key=lambda m:(sum(m),tuple(-e for e in reversed(m))));return m,(a[0].to_dict().get(m,fmpq(0)),a[1].to_dict().get(m,fmpq(0)))
 def normalize(self,a):return self.smul(a,self.invert_coefficient(self.leading(a)[1]))
 def parse(self,s):
  p=fmpq_mpoly(s,self.raw);a={};b={}
  for m,c in p.to_dict().items():
   aa,bb=self.qpower(int(m[0]));mm=m[1:];a[mm]=a.get(mm,fmpq(0))+aa*c;b[mm]=b.get(mm,fmpq(0))+bb*c
  return self.ctx.from_dict(a),self.ctx.from_dict(b)
 def normal_zero(self,f,G,leading=None):
  leading=leading or[self.leading(g)[0]for g in G]
  while any(f):
   m,c=self.leading(f);j=next((j for j,l in enumerate(leading)if all(a>=b for a,b in zip(m,l))),None)
   if j is None:return False
   f=self.sub(f,self.mshift(self.smul(G[j],c),tuple(a-b for a,b in zip(m,leading[j]))))
  return True
