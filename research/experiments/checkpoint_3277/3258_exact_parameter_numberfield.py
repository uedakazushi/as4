"""Native rational number-field arithmetic for finite frame-locus discovery."""
from flint import fmpq_poly,fmpq
class NumberField:
 def __init__(self,mod):
  self.mod=mod/mod.leading_coefficient();self.zero=fmpq_poly([]);self.one=fmpq_poly([1]);assert self.mod.degree()>0
 def val(self,c):return (c if isinstance(c,fmpq_poly)else fmpq_poly([c]))%self.mod
 def mul(self,a,b):return (a*b)%self.mod
 def inv(self,a):
  d,s,t=a.xgcd(self.mod);assert d.degree()==0;v=(s/d[0])%self.mod;assert self.mul(a,v)==self.one;return v
 def trim(self,p):
  while p and not p[-1]:p.pop()
  return p
 def monic(self,p):
  p=self.trim(p[:])
  if not p:return p
  s=self.inv(p[-1]);return [self.mul(s,c)for c in p]
 def divrem(self,a,b):
  a=self.trim(a[:]);b=self.trim(b[:]);assert b;q=[self.zero for _ in range(max(0,len(a)-len(b)+1))];ib=self.inv(b[-1])
  while a and len(a)>=len(b):
   k=len(a)-len(b);s=self.mul(a[-1],ib);q[k]=s
   for j,c in enumerate(b):a[k+j]-=self.mul(s,c)
   self.trim(a)
  return self.trim(q),a
 def gcd(self,a,b):
  a=self.monic(a);b=self.monic(b)
  while b:a,b=b,self.monic(self.divrem(a,b)[1])
  return self.monic(a)
 def convert(self,p):
  dd={}
  for m,c in p.to_dict().items():
   d=dd.setdefault(int(m[0]),{});d[int(m[1])]=c
  ans=[self.zero for _ in range(int(p.degrees()[0])+1)]
  for k,d in dd.items():
   co=[fmpq(0)]*(max(d)+1)
   for e,c in d.items():co[e]=c
   ans[k]=fmpq_poly(co)%self.mod
  return self.trim(ans)
 def encode(self,p):return [[str(c)for c in a]for a in p]
