from flint import fmpq_mpoly

def make_space(ctx):
 g=ctx.gens();ell=g[-1];factors=(ell,ell-1,ell+1)
 class L:
  __slots__=('p','powers','cache')
  def __init__(self,p,powers=(0,0,0)):
   powers=list(powers);self.cache=None
   if not p:self.p=p;self.powers=(0,0,0);return
   k=int(p.term_content().monoms()[0][-1])
   if k:p=p//ell**k;powers[0]+=k
   for i in [1,2]:
    while p.total_degree()>0:
     q,r=divmod(p,factors[i])
     if r:break
     p=q;powers[i]+=1
   self.p=p;self.powers=tuple(powers)
  def __bool__(self):return bool(self.p)
  def __neg__(self):return L(-self.p,self.powers)
  def __add__(self,o):
   if not self:return o
   if not o:return self
   powers=tuple(min(a,b)for a,b in zip(self.powers,o.powers));p=self.p;q=o.p
   for F,a,b,c in zip(factors,self.powers,o.powers,powers):p*=F**(a-c);q*=F**(b-c)
   return L(p+q,powers)
  def __sub__(self,o):return self+-o
  def __mul__(self,o):return L(self.p*o.p,tuple(a+b for a,b in zip(self.powers,o.powers)))
  def groups(self):
   if self.cache is None:
    dd={}
    for m,c in self.p.to_dict().items():dd.setdefault(m[:12],{})[(0,)*12+(m[-1],)]=c
    self.cache={m:L(ctx.from_dict(d),self.powers)for m,d in dd.items()}
   return self.cache
  def coefficient(self,m):return self.groups().get(m,zero)
  def unit(self):return bool(self.p)and self.p.total_degree()==0
  def inverse_unit(self):assert self.unit();return L(ctx.constant(1/self.p.leading_coefficient()),tuple(-a for a in self.powers))
  def encode(self):return {'polynomial':str(self.p),'powers':list(self.powers)}
 zero=L(ctx.constant(0));one=L(ctx.constant(1))
 def decode(r):return L(fmpq_mpoly(r['polynomial'],ctx),r['powers'])
 return L,zero,one,decode
