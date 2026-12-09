"""Exact quadratic towers with unchanged native coefficient bounds.

Every stored scalar coordinate is checked at degree100/40000bits.
One shared budget permits at most one million quadratic products.
No irreducibility assumption is needed for verified unit division.
"""
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_hi_native_quotient import field_bounds


class Budget:
    def __init__(self):self.products=0;self.maxdegree=0
    def check(self,value):
        if isinstance(value,Fraction):self.check(value.a);self.check(value.b);return
        assert isinstance(value,GaussianMultivariateFraction);field_bounds(value)
        self.maxdegree=max(self.maxdegree,*(int(p.degrees()[0])for p in[value.real,value.imag,value.den]))
    def product(self):self.products+=1;assert self.products<=1000000,'one million quadratic products gate'


class Field:
    def __init__(self,base,square,budget):
        self.base=base;self.budget=budget;self.square=base(square);budget.check(self.square)
        self.zero=Fraction(self,base.zero,base.zero);self.one=Fraction(self,base.one,base.zero);self.generator=Fraction(self,base.zero,base.one)
    def __call__(self,value):
        if isinstance(value,Fraction)and value.F is self:return value
        return Fraction(self,self.base(value),self.base.zero)
    def descendant(self,other):
        p=other
        while isinstance(p,Field):
            if p is self:return True
            p=p.base
        return False


class Fraction:
    __slots__=('F','a','b')
    def __init__(self,F,a,b):self.F=F;self.a=F.base(a);self.b=F.base(b);F.budget.check(self.a);F.budget.check(self.b)
    def __bool__(self):return bool(self.a or self.b)
    def higher(self,other):return isinstance(other,Fraction)and other.F is not self.F and self.F.descendant(other.F)
    def __eq__(self,other):
        if self.higher(other):return NotImplemented
        other=self.F(other);return self.a==other.a and self.b==other.b
    def __neg__(self):return Fraction(self.F,-self.a,-self.b)
    def __add__(self,other):
        if self.higher(other):return NotImplemented
        other=self.F(other);return Fraction(self.F,self.a+other.a,self.b+other.b)
    __radd__=__add__
    def __sub__(self,other):
        if self.higher(other):return NotImplemented
        return self+-self.F(other)
    def __rsub__(self,other):return self.F(other)+-self
    def __mul__(self,other):
        if self.higher(other):return NotImplemented
        other=self.F(other);F=self.F;F.budget.product()
        if not self.b:return Fraction(F,self.a*other.a,self.a*other.b)
        if not other.b:return Fraction(F,self.a*other.a,self.b*other.a)
        return Fraction(F,self.a*other.a+F.square*self.b*other.b,self.a*other.b+self.b*other.a)
    __rmul__=__mul__
    def conjugate(self):return Fraction(self.F,self.a,-self.b)
    def norm(self):
        result=self.a*self.a-self.F.square*self.b*self.b;self.F.budget.check(result);return result
    def __truediv__(self,other):
        if self.higher(other):return NotImplemented
        other=self.F(other)
        if not other.b:
            if not other.a:raise ZeroDivisionError('zero quadratic base denominator')
            return Fraction(self.F,self.a/other.a,self.b/other.a)
        nn=other.norm()
        if not nn:raise ZeroDivisionError('nonunit in quadratic coefficient algebra')
        result=self*other.conjugate();return Fraction(self.F,result.a/nn,result.b/nn)
    def __rtruediv__(self,other):return self.F(other)/self
    def __pow__(self,n):
        n=int(n);assert abs(n)<=64
        if n<0:return(self.F.one/self)**(-n)
        result=self.F.one;base=self
        while n:
            if n&1:result*=base
            n//=2
            if n:base*=base
        return result
    def __repr__(self):return 'BoundedQuadraticFraction'
