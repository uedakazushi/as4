"""Native QQ(i)(n,t) with both parameter-degree bounds checked on every result."""
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction


class Field:
    def __init__(self,*parameters):
        self.native=GaussianMultivariateFunctionField(*parameters);self.parameters=self.native.parameters;self.context=self.native.context;self.multiplications=0;self.max_degrees=[0]*len(parameters);self.zero=Element(self,self.native.zero);self.one=Element(self,self.native.one)
    def __call__(self,value):
        if isinstance(value,Element):assert value.field is self;return value
        assert not isinstance(value,NativeQuadraticFraction),'explicit tower embedding required'
        if isinstance(value,GaussianMultivariateFraction):assert value.K is self.native;return Element(self,value)
        return Element(self,self.native(value))
    def bound(self,raw):
        for p in[raw.real,raw.imag,raw.den]:
            data=p.to_dict();assert len(data)<=100000,'field100000terms'
            for j,d in enumerate(p.degrees()):self.max_degrees[j]=max(self.max_degrees[j],int(d));assert d<=100,('fieldparameterdegree100',j,int(d))
            assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in data.values()),'fieldcoefficient40000bit'
        return raw


class Element:
    __slots__=('field','raw')
    def __init__(self,field,raw):self.field,self.raw=field,field.bound(raw)
    @property
    def real(self):return self.raw.real
    @property
    def imag(self):return self.raw.imag
    @property
    def den(self):return self.raw.den
    def __bool__(self):return bool(self.raw)
    def __eq__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return self.raw==self.field(other).raw
    def __neg__(self):return Element(self.field,-self.raw)
    def __add__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return Element(self.field,self.raw+self.field(other).raw)
    __radd__=__add__
    def __sub__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return Element(self.field,self.raw-self.field(other).raw)
    def __rsub__(self,other):return self.field(other)-self
    def __mul__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        self.field.multiplications+=1;assert self.field.multiplications<=1000000,'nativefield1000000products';return Element(self.field,self.raw*self.field(other).raw)
    __rmul__=__mul__
    def __truediv__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return Element(self.field,self.raw/self.field(other).raw)
    def __rtruediv__(self,other):return self.field(other)/self
    def __pow__(self,n):
        n=int(n)
        if n<0:return(self.field.one/self)**(-n)
        out=self.field.one;base=self
        while n:
            if n&1:out*=base
            n//=2
            if n:base*=base
        return out
    def conjugate(self):return Element(self.field,GaussianMultivariateFraction(self.raw.K,self.real,-self.imag,self.den))
    def norm(self):return self*self.conjugate()
    def __repr__(self):return 'BoundedGaussianFunction'
