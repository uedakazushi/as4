"""Exact Q(k) arithmetic with an explicitly factored denominator pool.

Every denominator factorization is multiplied back. Operations cancel
only exact primitive polynomial factors and integer content;no sampling,
unknown-factor cancellation,or polynomial gcd is used during reduction.
"""
import math
from flint import fmpz_poly
from first_I_univariate_fraction import UF,Z,O


class Pool:
    def __init__(self,values):
        self.factorizations={};factors={}
        for q in values:
            key=tuple(map(int,q.den.coeffs()))
            if key in self.factorizations:continue
            c,ff=q.den.factor();prod=fmpz_poly([c]);record=[]
            for f,e in ff:
                assert f.leading_coefficient()>0;prod*=f**e;fk=tuple(map(int,f.coeffs()));factors[fk]=f;record.append((fk,int(e)))
            assert prod==q.den and int(c)>0
            self.factorizations[key]=(int(c),record)
        self.keys=sorted(factors,key=lambda k:(len(k),k));self.factors=[factors[k]for k in self.keys];self.where={k:i for i,k in enumerate(self.keys)};self.powers={}
        self.zero=self.make(Z,1,[0]*len(self.keys));self.one=self.make(O,1,[0]*len(self.keys))
    def power(self,i,n):
        assert 0<=n<=512,'denominator factor exponent512'
        key=i,n
        if key not in self.powers:self.powers[key]=self.factors[i]**n
        return self.powers[key]
    def make(self,n,c,e):
        assert c>0
        if not n:c=1;e=[0]*len(e)
        else:
            for i in range(len(e)):
                while e[i]:
                    q,r=divmod(n,self.factors[i])
                    if r:break
                    n=q;e[i]-=1
            h=math.gcd(int(n.content()),c);n//=h;c//=h
        q=object.__new__(FF);q.pool=self;q.num=n;q.constant=c;q.exponents=tuple(e);return q
    def convert(self,q):
        c,record=self.factorizations[tuple(map(int,q.den.coeffs()))];e=[0]*len(self.keys)
        for key,h in record:e[self.where[key]]=h
        return self.make(q.num,c,e)


class FF:
    __slots__=('pool','num','constant','exponents')
    def __bool__(self):return bool(self.num)
    def __neg__(self):
        q=object.__new__(FF);q.pool=self.pool;q.num=-self.num;q.constant=self.constant;q.exponents=self.exponents;return q
    def __add__(self,b):
        if isinstance(b,int):b=self.pool.make(fmpz_poly([b]),1,[0]*len(self.exponents))
        assert b.pool is self.pool
        if not self:return b
        if not b:return self
        e=[max(x,y)for x,y in zip(self.exponents,b.exponents)];c=math.lcm(self.constant,b.constant);a=self.num*(c//self.constant);d=b.num*(c//b.constant)
        for i,h in enumerate(e):
            if h>self.exponents[i]:a*=self.pool.power(i,h-self.exponents[i])
            if h>b.exponents[i]:d*=self.pool.power(i,h-b.exponents[i])
        return self.pool.make(a+d,c,e)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __mul__(self,b):
        if isinstance(b,int):return self.pool.make(self.num*b,self.constant,list(self.exponents))
        assert b.pool is self.pool
        if not self or not b:return self.pool.zero
        return self.pool.make(self.num*b.num,self.constant*b.constant,[x+y for x,y in zip(self.exponents,b.exponents)])
    __rmul__=__mul__
    def denominator(self):
        d=fmpz_poly([self.constant])
        for i,e in enumerate(self.exponents):
            if e:d*=self.pool.power(i,e)
        return d
    def complexity(self):return len(self.num)+sum(f.degree()*e for f,e in zip(self.pool.factors,self.exponents))+1


def self_check():
    x=fmpz_poly([0,1]);a=x-1;b=x+2;c=x*x+1
    values=[UF(0),UF(1),UF(-1)]
    for i in range(1,10):values.append(UF((x-i)*a,(i+1)*a*b**(i%3+1)*c))
    pool=Pool(values);count=0
    for au in values:
        a=pool.convert(au)
        for bu in values:
            b=pool.convert(bu)
            for f,u in[(a+b,au+bu),(a-b,au-bu),(a*b,au*bu)]:
                assert f.num*u.den==u.num*f.denominator();count+=1
    return count
