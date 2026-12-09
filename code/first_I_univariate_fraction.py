"""Exact Q(k) fractions using univariate FLINT gcd and cross cancellation."""
from flint import fmpz_poly

Z=fmpz_poly([]);O=fmpz_poly([1])


class UF:
    __slots__=('num','den')
    def __init__(self,n=0,d=1):
        n=fmpz_poly([n])if isinstance(n,int)else n;d=fmpz_poly([d])if isinstance(d,int)else d
        assert d
        g=n.gcd(d);self.num=n//g;self.den=d//g
        if self.den.leading_coefficient()<0:self.num=-self.num;self.den=-self.den
    @classmethod
    def normalized(cls,n,d):
        assert d
        q=object.__new__(cls);q.num=n;q.den=d
        if d.leading_coefficient()<0:q.num=-n;q.den=-d
        return q
    def __bool__(self):return bool(self.num)
    def __neg__(self):return UF.normalized(-self.num,self.den)
    def __add__(self,b):
        if isinstance(b,int):b=UF(b)
        if not self:return b
        if not b:return self
        g=self.den.gcd(b.den);a=self.den//g;d=b.den//g;n=self.num*d+b.num*a
        if not n:return UZERO
        h=n.gcd(g);return UF.normalized(n//h,a*(b.den//h))
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __mul__(self,b):
        if isinstance(b,int):b=UF(b)
        if not self or not b:return UZERO
        g=self.num.gcd(b.den);h=b.num.gcd(self.den)
        return UF.normalized((self.num//g)*(b.num//h),(self.den//h)*(b.den//g))
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,int):b=UF(b)
        assert b
        return self*UF.normalized(b.den,b.num)
    def complexity(self):return len(self.num)+len(self.den)
    def __eq__(self,b):
        if isinstance(b,int):b=UF(b)
        return isinstance(b,UF)and self.num==b.num and self.den==b.den


UZERO=UF();UONE=UF(1)


def self_check():
    x=fmpz_poly([0,1]);cases=[UF(0),UF(1),UF(-1)]
    for i in range(1,10):cases.append(UF((x-i)*(x+2*i),i*(x-i)*(x+i+1)))
    count=0
    for a in cases:
        for b in cases:
            for c,n,d in[(a+b,a.num*b.den+b.num*a.den,a.den*b.den),(a-b,a.num*b.den-b.num*a.den,a.den*b.den),(a*b,a.num*b.num,a.den*b.den)]:
                assert c.num*d==n*c.den and c.num.gcd(c.den)==O and c.den.leading_coefficient()>0;count+=1
            if b:
                c=a/b;assert c.num*a.den*b.num==a.num*b.den*c.den and c.num.gcd(c.den)==O;count+=1
    return count
