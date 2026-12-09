"""Exact Q(i)(x) arithmetic using FLINT polynomials over Q.

Elements are (A+iB)/D with A,B,D in Q[x] and D monic. Removing
gcd(A,B,D) gives a canonical common real denominator. This avoids treating
the parameter as real analytically: i is the algebraic root i^2=-1.
"""
from flint import fmpq, fmpq_poly
import sympy as s


class GaussianUnivariateField:
    def __init__(self, variable):
        self.variable = variable
        self.zero = GaussianFraction(self, fmpq_poly(), fmpq_poly(), fmpq_poly([1]))
        self.one = GaussianFraction(self, fmpq_poly([1]), fmpq_poly(), fmpq_poly([1]))

    def __call__(self, value):
        if isinstance(value, GaussianFraction):
            assert value.K is self
            return value
        return self.from_sympy(s.sympify(value))

    def from_sympy(self, expression):
        numerator, denominator = s.cancel(expression).as_numer_denom()

        def parts(expression):
            poly = s.Poly(expression, self.variable, domain=s.QQ_I)
            if poly.is_zero:
                return fmpq_poly(), fmpq_poly()
            real, imag = [fmpq(0)] * (poly.degree()+1), [fmpq(0)] * (poly.degree()+1)
            for (exponent,), coefficient in poly.terms():
                a, b = coefficient.as_real_imag()
                real[exponent] = fmpq(int(a.p), int(a.q))
                imag[exponent] = fmpq(int(b.p), int(b.q))
            return fmpq_poly(real), fmpq_poly(imag)

        a, b = parts(numerator)
        c, d = parts(denominator)
        return GaussianFraction(self, a*c+b*d, b*c-a*d, c*c+d*d)

    def to_sympy(self, value):
        value = self(value)

        def expression(poly):
            return sum((s.Rational(str(co))*self.variable**j
                        for j, co in enumerate(poly.coeffs())), s.S.Zero)

        return (expression(value.a)+s.I*expression(value.b))/expression(value.d)


class GaussianFraction:
    __slots__ = ('K', 'a', 'b', 'd', '_inverse')

    def __init__(self, field, real, imag, denominator, reduce=True):
        if not denominator:
            raise ZeroDivisionError
        self.K, self._inverse = field, None
        if not real and not imag:
            self.a, self.b, self.d = fmpq_poly(), fmpq_poly(), fmpq_poly([1])
            return
        if reduce and not denominator.is_one():
            common = real.gcd(imag).gcd(denominator)
            if not common.is_one():
                real, imag, denominator = real//common, imag//common, denominator//common
            leading = denominator.leading_coefficient()
            if leading != 1:
                real, imag, denominator = real/leading, imag/leading, denominator/leading
        self.a, self.b, self.d = real, imag, denominator

    def __bool__(self):
        return bool(self.a) or bool(self.b)

    def __eq__(self, other):
        other = self.K(other)
        return self.a*other.d == other.a*self.d and self.b*other.d == other.b*self.d

    def __neg__(self):
        return GaussianFraction(self.K, -self.a, -self.b, self.d, False)

    def __add__(self, other):
        other = self.K(other)
        if not self:
            return other
        if not other:
            return self
        if self.d == other.d:
            return GaussianFraction(self.K, self.a+other.a, self.b+other.b, self.d)
        return GaussianFraction(self.K, self.a*other.d+other.a*self.d,
                                self.b*other.d+other.b*self.d, self.d*other.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -self.K(other)

    def __rsub__(self, other):
        return self.K(other) + -self

    def __mul__(self, other):
        other = self.K(other)
        if not self or not other:
            return self.K.zero
        return GaussianFraction(self.K, self.a*other.a-self.b*other.b,
                                self.a*other.b+self.b*other.a, self.d*other.d)

    __rmul__ = __mul__

    def inverse(self):
        if not self:
            raise ZeroDivisionError
        if self._inverse is None:
            self._inverse = GaussianFraction(self.K, self.a*self.d, -self.b*self.d,
                                             self.a*self.a+self.b*self.b)
        return self._inverse

    def __truediv__(self, other):
        return self * self.K(other).inverse()

    def __repr__(self):
        return f'({self.a}+i*({self.b}))/({self.d})'
