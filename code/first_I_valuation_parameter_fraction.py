"""Exact fractions with SIGNED powers of known parameter factors.

Track numerator factors as well as denominator factors. Multiplication of
factor-free cores needs no polynomial division; addition extracts shared
powers before expanding. Only exact divisions remove a numerator factor.
"""
import first_I_factored_parameter_fraction as base
PC=base.PC;STATS={'add':0,'mul':0,'exact_cancellations':0,'modular_skips':0}

def power(i,n):
    assert 0<=n<=256,'finite signed-valuation power-difference gate'
    while len(base.POWERS[i])<=n:base.POWERS[i].append(base.POWERS[i][-1]*base.FACTORS[i])
    return base.POWERS[i][n]

class VF:
    __slots__=('num','valuations','values')
    def __init__(self,numerator=0,valuations=None,normalize=True,values=None):
        self.num=numerator if isinstance(numerator,base.fmpq_mpoly)else PC.constant(numerator);v=list(valuations or[0]*len(base.FACTORS));assert len(v)==len(base.FACTORS)
        cache=list(values)if values is not None else[base.evaluate(self.num,i)for i in range(len(v))]if base.SCREEN else None
        if not self.num:self.valuations=(0,)*len(v);self.values=tuple(cache)if cache is not None else None;return
        if normalize:
            for i,f in enumerate(base.FACTORS):
                while True:
                    if base.SCREEN and cache[i]is not None and cache[i]:STATS['modular_skips']+=1;break
                    q,r=divmod(self.num,f)
                    if r:break
                    self.num=q;v[i]+=1;STATS['exact_cancellations']+=1;assert v[i]<=128,'finite valuation128 gate'
                    if base.SCREEN:
                        for j,a in enumerate(cache):
                            if a is not None:cache[j]=a*base.FACTOR_INVERSES[i][j]%base.PRIME if base.FACTOR_VALUES[i][j]else base.evaluate(q,j)
        assert all(-128<=e<=128 for e in v),'finite valuation128 gate';self.valuations=tuple(v);self.values=tuple(cache)if cache is not None else None
    @classmethod
    def from_old(cls,value):
        n=PC.from_dict(value.num.to_dict());d=PC.from_dict(value.den.to_dict());v=[]
        for f in base.FACTORS:
            e=0
            while True:
                q,r=divmod(d,f)
                if r:break
                d=q;e-=1
            v.append(e)
        dd=d.to_dict();assert len(dd)==1 and next(iter(dd))==(0,0),'denominator outside fixed support';constant=next(iter(dd.values()));assert constant
        return cls(n/constant,v)
    def __bool__(self):return bool(self.num)
    def __neg__(self):return VF(-self.num,self.valuations,False,tuple(-a%base.PRIME if a is not None else None for a in self.values)if base.SCREEN else None)
    def __add__(self,other):
        if not isinstance(other,VF):other=VF(other)
        STATS['add']+=1
        if not self:return other
        if not other:return self
        v=tuple(min(a,b)for a,b in zip(self.valuations,other.valuations));a=self.num;b=other.num;av=list(self.values)if base.SCREEN else None;bv=list(other.values)if base.SCREEN else None
        for i,e in enumerate(v):
            if self.valuations[i]!=e:
                d=self.valuations[i]-e;a=a*power(i,d)
                if base.SCREEN:av=[x*pow(base.FACTOR_VALUES[i][j],d,base.PRIME)%base.PRIME if x is not None else None for j,x in enumerate(av)]
            if other.valuations[i]!=e:
                d=other.valuations[i]-e;b=b*power(i,d)
                if base.SCREEN:bv=[x*pow(base.FACTOR_VALUES[i][j],d,base.PRIME)%base.PRIME if x is not None else None for j,x in enumerate(bv)]
        cache=tuple((x+y)%base.PRIME if x is not None and y is not None else None for x,y in zip(av,bv))if base.SCREEN else None
        return VF(a+b,v,True,cache)
    __radd__=__add__
    def __sub__(self,other):return self+(-other if isinstance(other,VF)else-other)
    def __mul__(self,other):
        if not isinstance(other,VF):other=VF(other)
        STATS['mul']+=1
        if not self or not other:return VF()
        cache=tuple(a*b%base.PRIME if a is not None and b is not None else None for a,b in zip(self.values,other.values))if base.SCREEN else None
        # Known irreducible factors cannot divide a product of cores if
        # neither core contains them. Unreduced products are also exact.
        return VF(self.num*other.num,tuple(a+b for a,b in zip(self.valuations,other.valuations)),False,cache)
    __rmul__=__mul__
    def pair(self):
        n=self.num;d=PC.constant(1)
        for i,e in enumerate(self.valuations):
            if e>0:n=n*power(i,e)
            elif e<0:d=d*power(i,-e)
        return n,d
    def encode(self):return {'factor_free_rational_coefficient_core':str(self.num),'signed_fixed_factor_valuations':list(self.valuations)}
