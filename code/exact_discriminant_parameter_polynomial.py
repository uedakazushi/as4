"""Exact discriminant-curve arithmetic, with units xi and xi±2 only.

The fourteenth context variable eta is unused. Reject every nonzero eta
exponent, eta Laurent shift and third localization shift.
"""
from flint import fmpq_mpoly

def make_discriminant_Laurent_space(ctx):
 g=ctx.gens();assert len(g)==14
 localization_factors=(g[-2]-2,g[-2]+2,g[-1])
 class Laurent:
  __slots__=('p','x','e','loc','cache','unit_data')
  def __init__(self,p,x=0,e=0,loc=(0,0,0)):
   self.cache=None;self.unit_data=None;loc=list(loc)
   if not p:self.p=p;self.x=self.e=0;self.loc=(0,0,0);return
   mon=p.term_content().monoms()[0];a,b=int(mon[-2]),int(mon[-1]);p=p if not(a or b)else p//(g[-2]**a*g[-1]**b)
   for k,F in enumerate(localization_factors):
    if loc[k]>0:p=p*F**loc[k];loc[k]=0
    while loc[k]<0:
     q,r=divmod(p,F)
     if r:break
     p=q;loc[k]+=1
   self.p=p;self.x=int(x+a);self.e=int(e+b);self.loc=tuple(loc)
   assert self.e==0 and self.loc[2]==0 and self.p.degrees()[-1]==0
  def __bool__(self):return bool(self.p)
  def __neg__(self):return Laurent(-self.p,self.x,self.e,self.loc)
  def __add__(self,o):
   if not self:return o
   if not o:return self
   x=min(self.x,o.x);e=min(self.e,o.e);loc=tuple(min(a,b)for a,b in zip(self.loc,o.loc));p=self.p*g[-2]**(self.x-x)*g[-1]**(self.e-e);q=o.p*g[-2]**(o.x-x)*g[-1]**(o.e-e)
   for k,F in enumerate(localization_factors):p=p*F**(self.loc[k]-loc[k]);q=q*F**(o.loc[k]-loc[k])
   return Laurent(p+q,x,e,loc)
  def __sub__(self,o):return self+-o
  def __mul__(self,o):return Laurent(self.p*o.p,self.x+o.x,self.e+o.e,tuple(a+b for a,b in zip(self.loc,o.loc)))
  def groups(self):
   if self.cache is None:
    d={}
    for m,c in self.p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
    self.cache={m:Laurent(ctx.from_dict(v),self.x,self.e,self.loc)for m,v in d.items()}
   return self.cache
  def coefficient(self,m):
   if self.cache is not None:return self.cache.get(m,zerolp)
   low=0;high=len(self.p)
   while low<high:
    middle=(low+high)//2
    if self.p.monomial(middle)[:12]>m:low=middle+1
    else:high=middle
   dd={}
   while low<len(self.p):
    mon=self.p.monomial(low)
    if mon[:12]!=m:break
    dd[(0,)*12+mon[-2:]]=self.p.coefficient(low);low+=1
   return Laurent(ctx.from_dict(dd),self.x,self.e,self.loc)if dd else zerolp
  def unit(self):
   if self.unit_data is not None:return self.unit_data is not False
   if not self.p or any(any(m[:12])for m in self.p.monoms()):self.unit_data=False;return False
   q=self.p;powers=[0,0,0]
   for k,F in enumerate(localization_factors):
    while q.total_degree()>0:
     qq,r=divmod(q,F)
     if r:break
     q=qq;powers[k]+=1
   if q.total_degree()!=0:self.unit_data=False;return False
   self.unit_data=(q.leading_coefficient(),powers);return True
  def inverse_unit(self):
   assert self.unit();co,powers=self.unit_data
   return Laurent(ctx.constant(1/co),-self.x,-self.e,tuple(-a-b for a,b in zip(self.loc,powers)))
  def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e,'localized_parameter_shifts':list(self.loc)}
 zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))
 def decode(record):
  loc=tuple(record.get('localized_parameter_shifts',(0,0,0)))
  assert len(loc)==3 and all(isinstance(v,int)for v in loc) and loc[2]==0
  assert record['eta_shift']==0
  assert isinstance(record['xi_shift'],int)and isinstance(record['eta_shift'],int)
  return Laurent(fmpq_mpoly(record['polynomial'],ctx),record['xi_shift'],record['eta_shift'],loc)
 return Laurent,zerolp,one,decode
