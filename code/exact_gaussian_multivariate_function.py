"""Native FLINT arithmetic in QQ(i)(parameters), with a quadratic extension.

No assertion of geometric regularity is made by this arithmetic module.
Elements retain real and imaginary numerator polynomials over a common
rational polynomial denominator; every cancellation is an exact gcd.
"""
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx

class GaussianMultivariateFunctionField:
    def __init__(self,*parameters):
        self.parameters=tuple(parameters)
        self.context=fmpq_mpoly_ctx.get(tuple(map(str,parameters)),ordering='lex')
        self.polynomial_zero=self.context.constant(0);self.polynomial_one=self.context.constant(1)
        self.zero=GaussianMultivariateFraction(self,self.polynomial_zero,self.polynomial_zero,self.polynomial_one,False)
        self.one=GaussianMultivariateFraction(self,self.polynomial_one,self.polynomial_zero,self.polynomial_one,False)

    def __call__(self,value):
        if isinstance(value,GaussianMultivariateFraction):
            assert value.K is self
            return value
        return self.from_sympy(s.sympify(value))

    @lru_cache(maxsize=20000)
    def from_sympy(self,expr):
        expr=s.cancel(s.expand(expr));num,den=expr.as_numer_denom()
        def polynomial(p):
            real={};imag={}
            for mon,co in s.Poly(p,*self.parameters,domain=s.QQ_I).terms():
                a,b=s.expand(co).as_real_imag();a=s.Rational(a);b=s.Rational(b)
                if a:real[mon]=fmpq(int(a.p),int(a.q))
                if b:imag[mon]=fmpq(int(b.p),int(b.q))
            return self.context.from_dict(real),self.context.from_dict(imag)
        nr,ni=polynomial(num);dr,di=polynomial(den)
        return GaussianMultivariateFraction(self,nr,ni,self.polynomial_one,False)/GaussianMultivariateFraction(self,dr,di,self.polynomial_one,False)

    def to_sympy(self,value):
        value=self(value)
        def polynomial(p):
            return sum((s.Rational(int(co.numerator),int(co.denominator))*s.prod(var**e for var,e in zip(self.parameters,mon))for mon,co in p.to_dict().items()),s.Integer(0))
        return s.cancel((polynomial(value.real)+s.I*polynomial(value.imag))/polynomial(value.den))

    def from_fraction_field(self,oldfield,value):
        """Typed QQ(i)(parameters) conversion, without printed fractions."""
        assert tuple(oldfield.symbols)==self.parameters
        assert oldfield.domain in(s.QQ,s.QQ_I)
        def polynomial(pp):
            real={};imag={}
            for mon,co in pp.terms():
                if oldfield.domain==s.QQ_I:a,b=co.x,co.y
                else:a,b=co,0
                if a:real[mon]=fmpq(int(a.numerator),int(a.denominator))
                if b:imag[mon]=fmpq(int(b.numerator),int(b.denominator))
            return self.context.from_dict(real),self.context.from_dict(imag)
        nr,ni=polynomial(value.numer);dr,di=polynomial(value.denom)
        return GaussianMultivariateFraction(self,nr,ni,self.polynomial_one,False)/GaussianMultivariateFraction(self,dr,di,self.polynomial_one,False)

    def to_fraction_field(self,targetfield,value):
        """Typed QQ(i)(parameters) image, allowing cancellation over QQ(i).

        This matters for all-fiber checks: a real common denominator can
        contain a removable conjugate factor over the Gaussian coefficient
        field, even when the represented function is regular.
        """
        assert tuple(targetfield.symbols)==self.parameters
        assert targetfield.domain==s.QQ_I
        value=self(value);R=targetfield.field.ring;ii=s.QQ_I.from_sympy(s.I)
        def rational(co):return s.QQ_I.convert(s.QQ.from_sympy(s.Rational(int(co.numerator),int(co.denominator))),s.QQ)
        numerator={}
        for mon,co in value.real.to_dict().items():numerator[mon]=rational(co)
        for mon,co in value.imag.to_dict().items():numerator[mon]=numerator.get(mon,s.QQ_I.zero)+ii*rational(co)
        denominator={mon:rational(co)for mon,co in value.den.to_dict().items()}
        return targetfield.field.new(R.from_dict(numerator),R.from_dict(denominator))

class GaussianMultivariateFraction:
    __slots__=('K','real','imag','den')
    def __init__(self,K,real,imag,den,normalize=True):
        assert den;self.K=K
        if not real and not imag:self.real=self.imag=K.polynomial_zero;self.den=K.polynomial_one;return
        if normalize:
            common=real.gcd(imag).gcd(den)
            real=real//common;imag=imag//common;den=den//common
            lc=den.leading_coefficient();real=real/lc;imag=imag/lc;den=den/lc
        self.real,self.imag,self.den=real,imag,den
    def __bool__(self):return bool(self.real or self.imag)
    def __eq__(self,other):
        other=self.K(other)
        return self.real*other.den==other.real*self.den and self.imag*other.den==other.imag*self.den
    def __neg__(self):return GaussianMultivariateFraction(self.K,-self.real,-self.imag,self.den,False)
    def __add__(self,other):
        other=self.K(other)
        if not self:return other
        if not other:return self
        if self.den==other.den:return GaussianMultivariateFraction(self.K,self.real+other.real,self.imag+other.imag,self.den)
        g=self.den.gcd(other.den);a=self.den//g;b=other.den//g
        return GaussianMultivariateFraction(self.K,self.real*b+other.real*a,self.imag*b+other.imag*a,self.den*b)
    __radd__=__add__
    def __sub__(self,other):return self+-self.K(other)
    def __rsub__(self,other):return self.K(other)+-self
    def __mul__(self,other):
        other=self.K(other)
        if not self or not other:return self.K.zero
        return GaussianMultivariateFraction(self.K,self.real*other.real-self.imag*other.imag,self.real*other.imag+self.imag*other.real,self.den*other.den)
    __rmul__=__mul__
    def __truediv__(self,other):
        other=self.K(other)
        if not other:raise ZeroDivisionError
        if not self:return self.K.zero
        if not other.imag:return GaussianMultivariateFraction(self.K,self.real*other.den,self.imag*other.den,self.den*other.real)
        if not other.real:return GaussianMultivariateFraction(self.K,self.imag*other.den,-self.real*other.den,self.den*other.imag)
        return GaussianMultivariateFraction(self.K,(self.real*other.real+self.imag*other.imag)*other.den,(self.imag*other.real-self.real*other.imag)*other.den,self.den*(other.real*other.real+other.imag*other.imag))
    def __rtruediv__(self,other):return self.K(other)/self
    def __pow__(self,power):
        power=int(power)
        if power<0:return(self.K.one/self)**(-power)
        result=self.K.one;base=self
        while power:
            if power&1:result*=base
            power//=2
            if power:base*=base
        return result
    def __repr__(self):return str(self.K.to_sympy(self))

class NativeQuadraticFunctionField:
    def __init__(self,base,square):
        self.base=base;self.square=base(square)
        self.zero=NativeQuadraticFraction(self,base.zero,base.zero)
        self.one=NativeQuadraticFraction(self,base.one,base.zero)
        self.generator=NativeQuadraticFraction(self,base.zero,base.one)
    def __call__(self,value):
        if isinstance(value,NativeQuadraticFraction):
            assert value.F is self
            return value
        return NativeQuadraticFraction(self,self.base(value),self.base.zero)

class NativeQuadraticFraction:
    __slots__=('F','a','b')
    def __init__(self,F,a,b):self.F,self.a,self.b=F,a,b
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,other):
        other=self.F(other);return self.a==other.a and self.b==other.b
    def __neg__(self):return NativeQuadraticFraction(self.F,-self.a,-self.b)
    def __add__(self,other):
        other=self.F(other);return NativeQuadraticFraction(self.F,self.a+other.a,self.b+other.b)
    __radd__=__add__
    def __sub__(self,other):return self+-self.F(other)
    def __rsub__(self,other):return self.F(other)+-self
    def __mul__(self,other):
        other=self.F(other)
        # Base-field operands need no quadratic norm or zero cross-products.
        # This matters when a small coefficient field is embedded in a tower.
        if not self.b:
            return NativeQuadraticFraction(self.F,self.a*other.a,self.a*other.b)
        if not other.b:
            return NativeQuadraticFraction(self.F,self.a*other.a,self.b*other.a)
        return NativeQuadraticFraction(self.F,self.a*other.a+self.F.square*self.b*other.b,self.a*other.b+self.b*other.a)
    __rmul__=__mul__
    def conjugate(self):return NativeQuadraticFraction(self.F,self.a,-self.b)
    def norm(self):return self.a*self.a-self.F.square*self.b*self.b
    def __truediv__(self,other):
        other=self.F(other)
        if not other.b:
            if not other.a:raise ZeroDivisionError
            return NativeQuadraticFraction(self.F,self.a/other.a,self.b/other.a)
        nn=other.norm()
        if not nn:raise ZeroDivisionError
        result=self*other.conjugate();return NativeQuadraticFraction(self.F,result.a/nn,result.b/nn)
    def __rtruediv__(self,other):return self.F(other)/self
    def __pow__(self,power):
        power=int(power)
        if power<0:return(self.F.one/self)**(-power)
        result=self.F.one;base=self
        while power:
            if power&1:result*=base
            power//=2
            if power:base*=base
        return result
