"""Exact polynomials in u over QQ[k]/(q), for caller-certified irreducible q.

All inverses use extended Euclid and are checked by exact multiplication.
Euclidean polynomial gcd, radical, saturation and coefficient encodings are
used to enumerate every geometric point of closed finite parameter fibers.
"""
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
z=fmpq_poly([]);o=fmpq_poly([1])
class NumberFieldPolynomial:
 def __init__(self,q):
  assert q.degree()>0 and q.leading_coefficient()==1
  self.q=q;self.cache={};self.context=fmpq_mpoly_ctx.get(('u','k'))
 def iv(self,a):
  key=tuple(map(str,a.coeffs()))
  if key not in self.cache:
   g,s,t=a.xgcd(self.q);assert g==o;v=s%self.q;assert (a*v)%self.q==o;self.cache[key]=v
  return self.cache[key]
 def trim(self,a):
  while a and not a[-1]:a.pop()
  return a
 def mul(self,a,b):
  if not a or not b:return []
  r=[z]*(len(a)+len(b)-1)
  for i,c in enumerate(a):
   for j,d in enumerate(b):r[i+j]+=(c*d)%self.q
  return self.trim([c%self.q for c in r])
 def sub(self,a,b):return self.trim([(a[i]if i<len(a)else z)-(b[i]if i<len(b)else z)for i in range(max(len(a),len(b)))])
 def dm(self,a,b):
  assert b;a=a[:];r=[z]*max(0,(len(a)-len(b)+1));iv=self.iv(b[-1])
  while a and len(a)>=len(b):
   k=len(a)-len(b);c=(a[-1]*iv)%self.q;r[k]=c
   for j,d in enumerate(b):a[k+j]=(a[k+j]-c*d)%self.q
   self.trim(a)
  return self.trim(r),a
 def gcd(self,a,b):
  while b:a,b=b,self.dm(a,b)[1]
  if not a:return []
  iv=self.iv(a[-1]);return [(c*iv)%self.q for c in a]
 def poly(self,s):
  p=fmpq_mpoly(s,self.context);d=p.to_dict();r=[]
  for i in range(int(p.degrees()[0])+1):r.append(fmpq_poly([d.get((i,j),0)for j in range(int(p.degrees()[1])+1)])%self.q)
  return self.trim(r)
 def mod(self,a,h):return self.dm(a,h)[1]
 def enc(self,a):return [list(map(str,c.coeffs()))for c in a]
 def dec(self,a):return [fmpq_poly(list(map(fmpq,c)))for c in a]
 def radical(self,h):
  d=[h[i]*i for i in range(1,len(h))];g=self.gcd(h,d);v,r=self.dm(h,g);assert not r;return v
 def sat(self,h,a):
  while len(h)>1:
   g=self.gcd(h,a)
   if len(g)<=1:break
   h,r=self.dm(h,g);assert not r
  return h
