"""Exact QQ[k,tau] localization with a fixed, verified denominator support.

The division by the monic fixed generators needs only +,-,*; no new
denominator factor can arise. Cancel by exact polynomial division rather
than repeated multivariate gcd. This is NOT a general rational-function field.
"""
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
PC=fmpq_mpoly_ctx.get(('k','tau'));FACTORS=[];POWERS=[];SCREEN=False
PRIME=1000000009;POINTS=[];FACTOR_VALUES=[];FACTOR_INVERSES=[];CONST_INVERSES={};EVAL_POWERS=[]
STATS={'add':0,'mul':0,'factor_remainders':0,'factor_cancellations':0}

def _coefficient(c):
    den=int(c.denominator)%PRIME
    if not den:return None
    if den not in CONST_INVERSES:CONST_INVERSES[den]=pow(den,-1,PRIME)
    return int(c.numerator)%PRIME*CONST_INVERSES[den]%PRIME

def evaluate(poly,index):
    if POINTS[index]is None:return None
    k,t=POINTS[index];kp,tp=EVAL_POWERS[index];out=0
    for(a,b),c in poly.to_dict().items():
        v=_coefficient(c)
        if v is None:return None
        while len(kp)<=a:kp.append(kp[-1]*k%PRIME)
        while len(tp)<=b:tp.append(tp[-1]*t%PRIME)
        out+=v*kp[a]*tp[b]
    return out%PRIME

def initialize(records,screen=False):
    global FACTORS,POWERS,SCREEN,POINTS,FACTOR_VALUES,FACTOR_INVERSES,EVAL_POWERS
    FACTORS=[fmpq_mpoly(r['polynomial'],PC)for r in records];POWERS=[[PC.constant(1),f]for f in FACTORS]
    SCREEN=screen
    if not screen:return
    small=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];POINTS=[]
    terms=[[(int(a),int(b),_coefficient(c))for(a,b),c in f.to_dict().items()]for f in FACTORS];assert all(c is not None for dd in terms for a,b,c in dd)
    def val(dd,k,t):return sum(c*pow(k,a,PRIME)*pow(t,b,PRIME)for a,b,c in dd)%PRIME
    for i,dd in enumerate(terms):
        dt=max(b for a,b,c in dd);candidates=[]
        if not dt:
            dk=max(a for a,b,c in dd);q=nmod_poly([sum(c for a,b,c in dd if a==j)for j in range(dk+1)],PRIME)
            roots=[-int(h[0])*pow(int(h[1]),-1,PRIME)%PRIME for h,e in q.factor()[1]if h.degree()==1]
            candidates=[(k,t)for k in roots for t in small]
        else:
            for k in small:
                q=nmod_poly([sum(c*pow(k,a,PRIME)for a,b,c in dd if b==j)%PRIME for j in range(dt+1)],PRIME)
                if q.degree()<=0:continue
                candidates.extend((k,-int(h[0])*pow(int(h[1]),-1,PRIME)%PRIME)for h,e in q.factor()[1]if h.degree()==1)
                if candidates:break
        point=max(candidates,key=lambda pt:sum(val(other,*pt)!=0 for other in terms),default=None)
        if point is not None:assert val(dd,*point)==0
        POINTS.append(point)
    EVAL_POWERS=[([1],[1])for point in POINTS];FACTOR_VALUES=[[evaluate(f,j)for j in range(len(FACTORS))]for f in FACTORS]
    FACTOR_INVERSES=[[pow(v,-1,PRIME)if v else None for v in row]for row in FACTOR_VALUES]
    STATS['modular_skips']=0

def power(i,n):
    assert 0<=n<=128,'finite factor-exponent gate'
    while len(POWERS[i])<=n:POWERS[i].append(POWERS[i][-1]*FACTORS[i])
    return POWERS[i][n]

class FF:
    __slots__=('num','exponents','values')
    def __init__(self,numerator=0,exponents=None,normalize=True,values=None):
        self.num=numerator if isinstance(numerator,fmpq_mpoly)else PC.constant(numerator);ex=list(exponents or[0]*len(FACTORS));assert len(ex)==len(FACTORS)and all(0<=e<=128 for e in ex),'finite factor-exponent gate'
        cache=list(values)if values is not None else[evaluate(self.num,i)for i in range(len(FACTORS))]if SCREEN else None
        if not self.num:self.exponents=(0,)*len(FACTORS);self.values=tuple(cache)if cache is not None else None;return
        if normalize:
            for i,e in enumerate(ex):
                while ex[i]:
                    # A nonzero value on F_i=0 only skips an unnecessary
                    # cancellation. Every positive cancellation is exact.
                    # Even an ineffective screen cannot change the value.
                    if SCREEN and cache[i]is not None and cache[i]:STATS['modular_skips']+=1;break
                    STATS['factor_remainders']+=1;q,r=divmod(self.num,FACTORS[i])
                    if r:break
                    self.num=q;ex[i]-=1;STATS['factor_cancellations']+=1
                    if SCREEN:
                        for j,v in enumerate(cache):
                            if v is not None:cache[j]=v*FACTOR_INVERSES[i][j]%PRIME if FACTOR_VALUES[i][j]else evaluate(q,j)
        self.exponents=tuple(ex)
        self.values=tuple(cache)if cache is not None else None
    @classmethod
    def from_old(cls,value):
        n=PC.from_dict(value.num.to_dict());d=PC.from_dict(value.den.to_dict());ex=[]
        for f in FACTORS:
            e=0
            while True:
                q,r=divmod(d,f)
                if r:break
                d=q;e+=1
            ex.append(e)
        dd=d.to_dict();assert len(dd)==1 and next(iter(dd))==(0,0),'denominator outside verified factor support';constant=next(iter(dd.values()));assert constant
        return cls(n/constant,ex,False)
    def __bool__(self):return bool(self.num)
    def __neg__(self):return FF(-self.num,self.exponents,False,tuple(-v%PRIME if v is not None else None for v in self.values)if SCREEN else None)
    def __add__(self,other):
        if not isinstance(other,FF):other=FF(other)
        STATS['add']+=1
        if not self:return other
        if not other:return self
        ex=tuple(max(a,b)for a,b in zip(self.exponents,other.exponents));a=self.num;b=other.num;av=list(self.values)if SCREEN else None;bv=list(other.values)if SCREEN else None
        for i,e in enumerate(ex):
            if e!=self.exponents[i]:
                delta=e-self.exponents[i];a=a*power(i,delta)
                if SCREEN:av=[v*pow(FACTOR_VALUES[i][j],delta,PRIME)%PRIME if v is not None else None for j,v in enumerate(av)]
            if e!=other.exponents[i]:
                delta=e-other.exponents[i];b=b*power(i,delta)
                if SCREEN:bv=[v*pow(FACTOR_VALUES[i][j],delta,PRIME)%PRIME if v is not None else None for j,v in enumerate(bv)]
        values=tuple((a+b)%PRIME if a is not None and b is not None else None for a,b in zip(av,bv))if SCREEN else None
        return FF(a+b,ex,True,values)
    __radd__=__add__
    def __sub__(self,other):return self+(-other if isinstance(other,FF)else-other)
    def __mul__(self,other):
        if not isinstance(other,FF):other=FF(other)
        STATS['mul']+=1
        if not self or not other:return FF()
        values=tuple(a*b%PRIME if a is not None and b is not None else None for a,b in zip(self.values,other.values))if SCREEN else None
        return FF(self.num*other.num,tuple(a+b for a,b in zip(self.exponents,other.exponents)),True,values)
    __rmul__=__mul__
    def pair(self):
        d=PC.constant(1)
        for i,e in enumerate(self.exponents):
            if e:d*=power(i,e)
        return self.num,d
    def encode(self):return {'rational_coefficient_numerator':str(self.num),'fixed_factor_exponents':list(self.exponents)}
