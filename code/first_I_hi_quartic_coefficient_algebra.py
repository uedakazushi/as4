"""Exact four-dimensional coefficient algebra over native QQ(i)(T).

Coordinates retain degree100/40000bit gates.Norms are separate scalar
eliminations:degree1600 follows by clearing the four denominators in each
of four columns (4*4*100);their coefficient gate is250000bits.
All inversions are certified by multiplication,including in product rings.
"""
import itertools
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_hi_native_quotient import Arithmetic,field_bounds,solve


def decode_field(B,c):
    def polynomial(values):return B.context.from_dict({(j,):fmpq(x)for j,x in enumerate(values)if fmpq(x)})
    return GaussianMultivariateFraction(B,polynomial(c['real']),polynomial(c['imag']),polynomial(c['den']))


def decode_basis(B,records):return[{tuple(m):decode_field(B,c)for m,c in row}for row in records]


class QuarticAlgebra:
    def __init__(self,B,basis):
        self.base=B;self.api=Arithmetic(B,basis);self.standard=self.api.standard_monomials();assert len(self.standard)==4 and self.standard[0]==(0,0)
        self.inverse_cache={};self.norm_cache={};self.multiplications=0
        self.table=[]
        for a in self.standard:
            row=[]
            for b in self.standard:
                rem=self.api.normal_form({(a[0]+b[0],a[1]+b[1]):B.one})[0];row.append([(k,rem[m])for k,m in enumerate(self.standard)if rem.get(m)])
            self.table.append(row)
        self.zero=Element(self,[B.zero]*4);self.one=Element(self,[B.one,B.zero,B.zero,B.zero]);self.basis=[Element(self,[B(int(i==j))for j in range(4)])for i in range(4)]
        self.s=self.from_polynomial({(1,0):B.one});self.u=self.from_polynomial({(0,1):B.one})
    def __call__(self,value):
        if isinstance(value,Element):assert value.F is self;return value
        assert not isinstance(value,NativeQuadraticFraction),'explicitly lift a quartic element into its quadratic extension'
        return Element(self,[self.base(value),self.base.zero,self.base.zero,self.base.zero])
    def from_polynomial(self,p):
        rem=self.api.normal_form(p)[0];return Element(self,[rem.get(m,self.base.zero)for m in self.standard])
    def matrix(self,a):
        columns=[(a*b).values for b in self.basis];return[list(row)for row in zip(*columns)]
    @staticmethod
    def key(a):
        return tuple(tuple(tuple((int(m[0]),str(c))for m,c in sorted(poly.to_dict().items()))for poly in[value.real,value.imag,value.den])for value in a.values)
    def inverse(self,a):
        if not a:raise ZeroDivisionError('zero coefficient-algebra element')
        key=self.key(a)
        if key in self.inverse_cache:return self.inverse_cache[key]
        try:values=solve(self.base,self.matrix(a),[self.base.one,self.base.zero,self.base.zero,self.base.zero])
        except StopIteration:raise ZeroDivisionError('nonunit coefficient-algebra element')
        result=Element(self,values);assert a*result==self.one
        if len(self.inverse_cache)<2000:self.inverse_cache[key]=result
        return result
    def norm(self,a):
        key=self.key(a)
        if key in self.norm_cache:return self.norm_cache[key]
        M=self.matrix(a);result=self.base.zero
        for pm in itertools.permutations(range(4)):
            value=self.base.one
            for j,k in enumerate(pm):value*=M[j][k]
            if sum(pm[i]>pm[j]for i in range(4)for j in range(i+1,4))%2:value=-value
            result+=value
            for poly in[result.real,result.imag,result.den]:
                assert poly.degrees()[0]<=1600,'scalar quartic norm degree1600 gate'
                assert all(abs(int(c.numerator)).bit_length()<=250000 and int(c.denominator).bit_length()<=250000 for c in poly.to_dict().values()),'scalar norm250000bit gate'
        if len(self.norm_cache)<2000:self.norm_cache[key]=result
        return result


class Element:
    __slots__=('F','values')
    def __init__(self,F,values):
        assert len(values)==4;self.F=F;self.values=tuple(F.base(c)for c in values)
        for c in self.values:field_bounds(c)
    def __bool__(self):return any(self.values)
    def __eq__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        other=self.F(other);return self.values==other.values
    def __neg__(self):return Element(self.F,[-c for c in self.values])
    def __add__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        other=self.F(other);return Element(self.F,[a+b for a,b in zip(self.values,other.values)])
    __radd__=__add__
    def __sub__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        return self+-self.F(other)
    def __rsub__(self,other):return self.F(other)+-self
    def __mul__(self,other):
        if isinstance(other,NativeQuadraticFraction):return NotImplemented
        other=self.F(other);F=self.F;F.multiplications+=1;assert F.multiplications<=1000000,'quartic multiplication count gate';out=[F.base.zero]*4
        for i,a in enumerate(self.values):
            if not a:continue
            for j,b in enumerate(other.values):
                if not b:continue
                value=a*b
                for k,c in F.table[i][j]:out[k]=out[k]+value*c
        return Element(F,out)
    __rmul__=__mul__
    def __truediv__(self,other):return self*self.F.inverse(self.F(other))
    def __rtruediv__(self,other):return self.F(other)*self.F.inverse(self)
    def __pow__(self,n):
        if n<0:return self.F.inverse(self)**(-n)
        result=self.F.one;base=self
        while n:
            if n&1:result=result*base
            base=base*base;n//=2
        return result
    def norm(self):return self.F.norm(self)
    def conjugate(self):raise NotImplementedError('no quartic automorphism is assumed')
    def __repr__(self):return 'QuarticCoefficientElement'
