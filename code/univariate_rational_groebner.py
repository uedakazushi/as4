"""Fraction-free Buchberger verification over QQ(q), with q content removed only."""
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
class RationalUnivariateGroebner:
 def __init__(self,names):
  self.names=tuple(names);self.ctx=fmpq_mpoly_ctx.get(('qq',)+self.names);self.zero=self.ctx.constant(0);self.one=self.ctx.constant(1);self.steps=0
 def groups(self,f):
  dd={}
  for m,c in f.to_dict().items():dd.setdefault(tuple(map(int,m[1:])),{})[int(m[0])]=c
  return {m:fmpq_poly([v.get(j,fmpq(0))for j in range(max(v)+1)])for m,v in dd.items()}
 def lift(self,p):return self.ctx.from_dict({(j,)+(0,)*len(self.names):c for j,c in enumerate(p.coeffs())if c})
 def mon(self,m):return self.ctx.from_dict({(0,)+tuple(m):fmpq(1)})
 def leading(self,f):
  dd=self.groups(f);m=max(dd,key=lambda m:(sum(m),tuple(-e for e in reversed(m))));return m,dd[m]
 def primitive(self,f):
  if not f:return f
  dd=self.groups(f);it=iter(dd.values());h=next(it)
  for p in it:
   h=h.gcd(p)
   if h.degree()==0:break
  if h.degree()>0:
   f,r=divmod(f,self.lift(h));assert not r
  return f
 def reduce_zero(self,f,G,leading=None):
  leading=leading or[self.leading(g)for g in G];f=self.primitive(f)
  while f:
   m,c=self.leading(f);j=next((j for j,(l,lc)in enumerate(leading)if all(a>=b for a,b in zip(m,l))),None)
   if j is None:return False
   l,lc=leading[j];h=c.gcd(lc);aa,ra=divmod(lc,h);bb,rb=divmod(c,h);assert not ra and not rb;f=self.lift(aa)*f-self.lift(bb)*self.mon(tuple(a-b for a,b in zip(m,l)))*G[j];f=self.primitive(f);self.steps+=1
  return True
 def spair(self,f,g,lf,lg):
  a,c=lf;b,d=lg;m=tuple(max(u,v)for u,v in zip(a,b));h=c.gcd(d);dc,rr=divmod(d,h);cc,ss=divmod(c,h);assert not rr and not ss
  return self.lift(dc)*self.mon(tuple(u-v for u,v in zip(m,a)))*f-self.lift(cc)*self.mon(tuple(u-v for u,v in zip(m,b)))*g
 def standard_monomials(self,G,limit):
  leading=[self.leading(g)[0]for g in G];zero=(0,)*len(self.names)
  if zero in leading:return set()
  seen={zero};queue=[zero]
  while queue:
   m=queue.pop()
   for j in range(len(self.names)):
    mm=list(m);mm[j]+=1;mm=tuple(mm)
    if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in leading):continue
    seen.add(mm);queue.append(mm);assert len(seen)<=limit
  return seen
