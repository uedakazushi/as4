"""Exact multivariate fraction-field row elimination using python-flint.

Used for high-degree generic Hilbert lower bounds. Every quotient checks the
original matrix times the coordinate map is zero; free coordinate rows are an
identity. Gaussian elimination gives the complementary rank. No floating point
or numerical parameter specialization is used.
"""
from flint import fmpq_mpoly_ctx,fmpq
import sympy as sp
class FractionField:
 def __init__(self,variables):
  self.variables=variables;self.ctx=fmpq_mpoly_ctx.get(tuple(map(str,variables)),ordering='lex');self.onepoly=self.ctx.constant(1);self.zeropoly=self.ctx.constant(0)
  self.zero=Fraction(self,self.zeropoly,self.onepoly,False);self.one=Fraction(self,self.onepoly,self.onepoly,False)
 def __call__(self,value):
  if isinstance(value,Fraction):
   assert value.K is self
   return value
  return Fraction(self,self.ctx.constant(value),self.onepoly,False)
 def from_sympy(self,value):
  n,d=sp.cancel(value).as_numer_denom()
  def conv(poly):return self.ctx.from_dict({m:fmpq(int(c.p),int(c.q)) for m,c in sp.Poly(poly,*self.variables,domain=sp.QQ).terms()})
  return Fraction(self,conv(n),conv(d))
class Fraction:
 __slots__=('K','n','d')
 def __init__(self,K,n,d,reduce=True):
  self.K=K
  if not d:raise ZeroDivisionError
  if not n:self.n=K.zeropoly;self.d=K.onepoly;return
  if reduce and not d.is_one():
   common=n.gcd(d);n=n//common;d=d//common
   lc=d.leading_coefficient();n=n/lc;d=d/lc
  self.n=n;self.d=d
 def __bool__(self):return bool(self.n)
 def __eq__(self,other):
  other=self.K(other);return self.n*other.d==other.n*self.d
 def __neg__(self):return Fraction(self.K,-self.n,self.d,False)
 def __add__(self,other):
  other=self.K(other)
  if not self:return other
  if not other:return self
  if self.d==other.d:return Fraction(self.K,self.n+other.n,self.d)
  return Fraction(self.K,self.n*other.d+other.n*self.d,self.d*other.d)
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __rsub__(self,other):return self.K(other)+-self
 def __mul__(self,other):
  other=self.K(other)
  if not self or not other:return self.K.zero
  return Fraction(self.K,self.n*other.n,self.d*other.d)
 __rmul__=__mul__
 def __truediv__(self,other):
  other=self.K(other);return Fraction(self.K,self.n*other.d,self.d*other.n)
 def __repr__(self):return '('+str(self.n)+')/('+str(self.d)+')'

import time

def quotient(data,ncols,K):
 active=[dict(row) for row in data.values() if row];piv=[];rows=[]
 while active:
  ind=min(range(len(active)),key=lambda i:len(active[i]));row=active.pop(ind);col=min(row);value=row[col]
  row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row);new=[]
  for other in active:
   c=other.get(col,K.zero)
   if c:
    other=dict(other)
    for j,v in row.items():
     value=other.get(j,K.zero)-c*v
     if value:other[j]=value
     else:other.pop(j,None)
   if other:new.append(other)
  active=new
 free=[i for i in range(ncols) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
 for col,row in reversed(list(zip(piv,rows))):
  out={}
  for j,v in row.items():
   if j==col:continue
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
  coord[col]={j:v for j,v in out.items() if v}
 for i,j in enumerate(free):assert coord[j]=={i:K.one}
 for row in data.values():
  out={}
  for j,v in row.items():
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)+v*c
  assert all(not v for v in out.values())
 return coord,free,piv

def hilbert(relations,K,last_degree):
 mult={i:{i:K.one} for i in range(4)};dimensions=[1,4];report=[];start=time.monotonic()
 for n in range(2,last_degree+1):
  data={}
  for prefix in range(dimensions[n-2]):
   for ell,relation in enumerate(relations):
    row={}
    for i,j,coefficient in relation:
     for k,value in mult[4*prefix+i].items():
      key=4*k+j;row[key]=row.get(key,K.zero)+coefficient*value
    row={k:value for k,value in row.items() if value}
    if row:data[len(relations)*prefix+ell]=row
  shape=(len(relations)*dimensions[n-2],4*dimensions[n-1]);mult,free,pivots=quotient(data,shape[1],K)
  dimensions.append(len(free));report.append({'degree':n,'shape':shape,'rank':len(pivots),'dimension':len(free),'free_columns':free})
  print('NATIVE DEGREE',n,'dimension',len(free),'elapsed',time.monotonic()-start,flush=True)
 return dimensions,report
