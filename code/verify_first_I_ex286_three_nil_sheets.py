#!/usr/bin/env python3
"""The three sheets of the generic h=0 incidence all fail the original Q equations."""
from functools import lru_cache, reduce

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_ex279_two_nil_incidence import PHYSICAL,archive,phase_columns
from verify_first_I_ex281_common_line_dimension import graph as original_graph
from verify_first_I_ex282_common_line_generic_curve import primitive_forms

BASE = fmpq_mpoly_ctx.get(("g","k"))
g,k = BASE.gens()
ONE,ZERO = BASE.constant(1),BASE.constant(0)


def gcd_many(values):
    return reduce(lambda left,right:left.gcd(right),values)


def extension(trace,norm):
    """Elements (a+b*x)/den, where x²-trace*x+norm=0."""
    class Element:
        def __init__(self,a,b=ZERO,den=ONE):
            a,b,den = a*ONE,b*ONE,den*ONE
            assert den
            common = gcd_many([a,b,den])
            a,b,den = (v//common for v in (a,b,den))
            lc = den.leading_coefficient()
            self.a,self.b,self.den = (v/lc for v in (a,b,den))

        def __add__(self,other):
            y = other if isinstance(other,Element) else Element(other)
            return Element(self.a*y.den+y.a*self.den,self.b*y.den+y.b*self.den,self.den*y.den)

        __radd__ = __add__

        def __neg__(self):
            return Element(-self.a,-self.b,self.den)

        def __sub__(self,other):
            return self+(-other)

        def __rsub__(self,other):
            return -self+other

        def __mul__(self,other):
            y = other if isinstance(other,Element) else Element(other)
            b2 = self.b*y.b
            return Element(self.a*y.a-norm*b2,self.b*y.a+self.a*y.b+trace*b2,self.den*y.den)

        __rmul__ = __mul__

        def numerator_norm(self):
            return self.a*(self.a+trace*self.b)+norm*self.b**2

        def inverse(self):
            return Element(self.den*(self.a+trace*self.b),-self.den*self.b,self.numerator_norm())

        def __truediv__(self,other):
            y = other if isinstance(other,Element) else Element(other)
            return self*y.inverse()

        def __rtruediv__(self,other):
            return self.inverse()*other

        def __pow__(self,exponent):
            if not exponent:
                return Element(1)
            if exponent == 1:
                return self
            half = self**(exponent//2)
            return half*half*self if exponent%2 else half*half

        def __bool__(self):
            return bool(self.a) or bool(self.b)
    return Element


def sheet(index):
    S = g**2+1
    trace,norm = (ZERO,-2*ONE) if index==0 else (g*(g**2+3),S**2)
    F = extension(trace,norm)
    h,x,ratio = F(g),F(0,1),F(k)
    if index==0:
        u = h*x
        v = x*ratio/(ratio-1)
        z = -1/x
    else:
        u = x/S
        if index==1:
            v = -h*(ratio+1)/(ratio+h**2)
            z = (h**2+1)/(2*h)
        else:
            v = ((1-h**2)*ratio-(1+h**2))/(2*h)
            z = h/(h**2+1)
        assert not (u+1/u-h*(h**2+3)/(h**2+1))
    t = z*(ratio+1)
    A = (u+v)/(1+u*v)
    r = u*A
    xi = -ratio*(ratio**3*u-2*ratio**2*u**2*t+ratio**2*u-2*ratio**2*t-2*ratio*u**2*t
                 +4*ratio*u*t**2-ratio*u-2*ratio*t-u)/(u*(ratio-1)*(ratio+1)**2)
    eta = -(ratio**3*u-ratio**2*u**2*t+ratio**2*u-ratio**2*t+2*ratio*u*t**2-ratio*u
            +u**2*t-u+t)/(t*(ratio+1)**2)
    delta = (r-1)*u*xi-(u-A)*eta
    e = (u**2-1)*(A**2-1)*(u-A)*(r-1)/delta
    n = (r**2+r+1+eta*e/(r-1))/r
    C = (e-n*A*(u-A)-u*A**3+1)/(A*(u**2-1))
    p = t/A
    x0 = -(u**2*(r+1)+r*(r+u**2)*p)/(2*r*(u**4-1))
    X = (1-p)/2
    assert not n.b
    if index:
        assert not (n*(h**2+1)+h**4+1)
    coords = (u,A,ratio,t)
    # All these elements and their conjugates are nonzero on this marked chart.
    unit_values = [ratio,ratio-1,ratio+1,ratio**2+1,ratio**2+2*ratio-1,u,u-1,u+1,u**2+1,
                   A,A-1,A+1,u-A,r-1,t,v,n,n-1,n+1,n-3,delta,e,u+v,u*v+1,h]
    if index:
        unit_values.append(h**2+1)
    if index==1:
        unit_values.append(ratio+h**2)
    units = {}
    for value in unit_values:
        for q in (value.numerator_norm(),value.den):
            assert q
            for factor,_ in q.factor()[1]:
                units[str(factor)] = factor
    return F,trace,norm,coords,(n,C,p,x0,X),list(units.values())


def primitive(q,units):
    assert q
    for f in units:
        common = q.gcd(f)
        while not common.is_constant():
            q = q//common
            common = q.gcd(f)
    return q


def m_evaluate(poly,coords,F):
    @lru_cache(None)
    def term(m):
        value = F(1)
        for q,j in zip(coords,m):
            value = value*q**j
        return value
    total = F(0)
    for m,vv in poly.to_dict().items():
        total += term(m)*vv
    return total


def pair_product(x,y,trace,norm):
    a,b = x
    c,d = y
    return a*c-norm*b*d,a*d+b*c+trace*b*d


def pair_difference(x,y):
    return x[0]-y[0],x[1]-y[1]


def pair_sum(x,y):
    return x[0]+y[0],x[1]+y[1]


def phase_map(F,coords,physical,units):
    u,A,ratio,_ = coords
    n,C,p,x0,X = physical

    @lru_cache(None)
    def monomial(en,eu,ea,ec,ek):
        return n**en*u**eu*A**ea*C**ec*ratio**ek

    components = []
    for row in phase_columns():
        values = [sum((monomial(*m[:5])*v for m,v in q.to_dict().items()),F(0)) for q in row]
        components.extend([values[0]*x0+values[1]*X+values[3]*p,values[2]])
    den = ONE
    for entry in components:
        assert primitive(entry.den,units).is_constant()
        den = den*entry.den//den.gcd(entry.den)
    pairs = [(x.a*(den//x.den),x.b*(den//x.den)) for x in components]
    content = gcd_many([q for pair in pairs for q in pair])
    assert primitive(content,units).is_constant()
    return [(a//content,b//content) for a,b in pairs]


def necessary_minors(index,forms):
    F,trace,norm,coords,physical,units = sheet(index)
    # The matching equations define actual generic solutions of both parent forms.
    assert all(not m_evaluate(f,coords,F) for f in forms)
    rows = phase_map(F,coords,physical,units)
    u,A,ratio,_ = coords
    n,C,p,x0,X = physical
    d_u = u+1/u
    # t=u+1/u has degree two only on the sqrt(2) sheet.
    c0,c1,dd = d_u.a,d_u.b,d_u.den
    assert primitive(dd,units).is_constant()
    if index:
        assert not c1
    ctx = fmpq_mpoly_ctx.get(tuple("v"+str(j) for j in range(12))+("x","y","t"))
    source = archive(PHYSICAL)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    necessary = {}
    for idx in (0,1,2,5):
        raw = source["all15_literal_original_Q_in_physical_unit_phase"][idx]
        q = fmpq_mpoly(raw["actual_literal_original_Q"],ctx)
        dn = max(m[12]+m[13] for m in q.to_dict())
        dt = max(m[14] for m in q.to_dict())
        res = [(ZERO,ZERO),(ZERO,ZERO),(ZERO,ZERO)]
        for m,vv in q.to_dict().items():
            degree = m[12]+m[13]
            scalar = vv*n.a**degree*n.den**(dn-degree)*dd**(dt-m[14])
            power = (scalar,ZERO)
            for _ in range(m[14]):
                power = pair_product(power,(c0,c1),trace,norm)
            ia,ib = [j for j,e in enumerate(m[:12]) for _ in range(e)]
            block = [(2*ia,2*ib,0),(2*ia,2*ib+1,1),(2*ia+1,2*ib,1),(2*ia+1,2*ib+1,2)]
            for a,b,j in block:
                term = pair_product(power,pair_product(rows[a],rows[b],trace,norm),trace,norm)
                res[j] = pair_sum(res[j],term)
        assert res[2] == (ZERO,ZERO)
        content = gcd_many(list(res[0])+list(res[1]))
        assert primitive(content,units).is_constant()
        necessary[idx] = [tuple(x//content for x in entry) for entry in res[:2]]
    output = []
    for left,right in ((2,5),(0,1),(0,2)):
        a0,b0 = necessary[left]
        a1,b1 = necessary[right]
        A,B = pair_difference(pair_product(a0,b1,trace,norm),pair_product(b0,a1,trace,norm))
        # Conjugate-unit checks above justify removing their factors from the norm.
        full = A*(A+trace*B)+norm*B**2
        polynomial = primitive(full,units)
        if index==0:
            content,factors = polynomial.factor()
            # In this sheet the two conjugate phase minors are proportional.
            assert all(m%2==0 for f,m in factors)
            polynomial = ONE
            for f,m in factors:
                polynomial *= f**(m//2)
        else:
            assert all(not m[0]%2 for m in polynomial.to_dict())
            polynomial = BASE.from_dict({(m[0]//2,m[1]):c for m,c in polynomial.to_dict().items()})
        output.append(polynomial)
    # In the descended variable g² lift each eliminant to g for exact gate cancellation.
    residuals = []
    for q in output[1:]:
        res = output[0].resultant(q,1)
        if index:
            res = BASE.from_dict({(2*m[0],m[1]):c for m,c in res.to_dict().items()})
        residuals.append(primitive(res,units))
    assert residuals[0].gcd(residuals[1]).is_constant()


if __name__ == "__main__":
    forms = primitive_forms(*original_graph())
    for index in range(3):
        necessary_minors(index,forms)
    print("PASS. All three closed sheets of the generic k²+1≠0 common-line incidence are AS-empty.")
