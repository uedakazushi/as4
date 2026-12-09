"""Signed known-factor valuations with exact,nonzero modular screens.

Normalize only sums. Products of factor-free cores are factor-free overQ.
Every modular test is solely a nondivisibility shortcut;any proposed
cancellation is still checked by exact integer polynomial division.
"""
import math
from flint import fmpz_poly,nmod_poly
from first_I_univariate_fraction import UF,Z,O
from first_I_univariate_factor_pool import Pool as DenominatorPool


class SignedPool:
    def __init__(self,values):
        self.base=DenominatorPool(values);self.factors=self.base.factors;self.where=self.base.where;self.factorizations=self.base.factorizations;self.screens=[]
        self.stats={'add':0,'multiply':0,'modular_nondivisibility_skips':0,'exact_division_trials':0,'exact_known_factor_removals':0}
        for f in self.factors:
            screen=None
            for prime in[1009,1013,1019]:
                if not int(f.leading_coefficient())%prime:continue
                image=nmod_poly(f.coeffs(),prime);ff=image.factor()[1];h=min((q for q,e in ff),key=lambda q:(q.degree(),tuple(map(int,q.coeffs()))))
                assert h.degree()>0 and not image%h;screen=(prime,h);break
            self.screens.append(screen)
        self.zero=self.make(Z,1,[0]*len(self.factors));self.one=self.make(O,1,[0]*len(self.factors))
    def power(self,i,n):return self.base.power(i,n)
    def make(self,n,constant,v,normalize=True):
        assert constant>0
        if not n:constant=1;v=[0]*len(v)
        elif normalize:
            cache={}
            for i,f in enumerate(self.factors):
                while True:
                    screen=self.screens[i]
                    if screen is not None:
                        prime,h=screen
                        if prime not in cache:cache[prime]=nmod_poly(n.coeffs(),prime)
                        if cache[prime]%h:
                            self.stats['modular_nondivisibility_skips']+=1;break
                    self.stats['exact_division_trials']+=1;q,r=divmod(n,f)
                    if r:break
                    n=q;v[i]+=1;self.stats['exact_known_factor_removals']+=1;cache={}
        if n:
            common=math.gcd(int(n.content()),constant);n//=common;constant//=common
        assert all(-512<=e<=512 for e in v),'signed valuation512 gate'
        q=object.__new__(SV);q.pool=self;q.num=n;q.constant=constant;q.valuations=tuple(v);return q
    def convert(self,q):
        c,ff=self.factorizations[tuple(map(int,q.den.coeffs()))];v=[0]*len(self.factors)
        for key,e in ff:v[self.where[key]]=-e
        return self.make(q.num,c,v)
    def clear(self,values):
        constant=math.lcm(*(q.constant for q in values));powers=[max(max(-q.valuations[i],0)for q in values)for i in range(len(self.factors))];D=fmpz_poly([constant])
        for i,e in enumerate(powers):
            if e:D*=self.power(i,e)
        out=[]
        for q in values:
            n=q.num*(constant//q.constant)
            for i,e in enumerate(powers):
                exponent=e+q.valuations[i];assert exponent>=0
                if exponent:n*=self.power(i,exponent)
            out.append(n)
        return D,out


class SV:
    __slots__=('pool','num','constant','valuations')
    def __bool__(self):return bool(self.num)
    def __neg__(self):return self.pool.make(-self.num,self.constant,list(self.valuations),False)
    def __add__(self,b):
        if isinstance(b,int):b=self.pool.make(fmpz_poly([b]),1,[0]*len(self.valuations))
        assert self.pool is b.pool;self.pool.stats['add']+=1
        if not self:return b
        if not b:return self
        v=[min(a,c)for a,c in zip(self.valuations,b.valuations)];constant=math.lcm(self.constant,b.constant);a=self.num*(constant//self.constant);c=b.num*(constant//b.constant)
        for i,e in enumerate(v):
            if self.valuations[i]!=e:a*=self.pool.power(i,self.valuations[i]-e)
            if b.valuations[i]!=e:c*=self.pool.power(i,b.valuations[i]-e)
        return self.pool.make(a+c,constant,v)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __mul__(self,b):
        self.pool.stats['multiply']+=1
        if isinstance(b,int):return self.pool.make(self.num*b,self.constant,list(self.valuations),False)
        assert self.pool is b.pool
        if not self or not b:return self.pool.zero
        return self.pool.make(self.num*b.num,self.constant*b.constant,[a+c for a,c in zip(self.valuations,b.valuations)],False)
    __rmul__=__mul__
    def complexity(self):return len(self.num)+sum(f.degree()*abs(e)for f,e in zip(self.pool.factors,self.valuations))+1
    def expanded(self):
        n=self.num;d=fmpz_poly([self.constant])
        for i,e in enumerate(self.valuations):
            if e>0:n*=self.pool.power(i,e)
            elif e<0:d*=self.pool.power(i,-e)
        return n,d


def self_check():
    x=fmpz_poly([0,1]);a=x-1;b=x+2;c=x*x+1;values=[UF(0),UF(1),UF(-1)]
    for i in range(1,10):values.append(UF((x-i)*a,(i+1)*a*b**(i%3+1)*c))
    pool=SignedPool(values);count=0
    for au in values:
        aa=pool.convert(au)
        for bu in values:
            bb=pool.convert(bu)
            for f,u in[(aa+bb,au+bu),(aa-bb,au-bu),(aa*bb,au*bu)]:
                n,d=f.expanded();assert n*u.den==u.num*d;count+=1
    # Modular zero is never sufficient for a cancellation.
    index=next(i for i,f in enumerate(pool.factors)if pool.screens[i]is not None);prime,h=pool.screens[index];n=pool.factors[index]+prime
    bad=pool.make(n,1,[0]*len(pool.factors));nn,dd=bad.expanded();assert nn==n*dd and bad.valuations[index]==0;count+=1
    sample=[pool.convert(q)for q in values];D,integer=pool.clear(sample)
    for q,y in zip(values,integer):assert y*q.den==D*q.num;count+=1
    assert pool.stats['modular_nondivisibility_skips']>0 and pool.stats['exact_division_trials']>0
    return count
