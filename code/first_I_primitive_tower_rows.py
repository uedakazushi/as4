"""Primitive real scalar normalization of rows in a bounded quadratic tower.

Only integer clearing uses degree24000;every returned field coordinate
retains degree100/40000bit/100000terms through the existing field wrapper.
The row scaling identities are checked coefficient by coefficient.
"""
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_diagonal_bounded_gaussian import Element


def leaves(c):return[c]if isinstance(c,Element)else leaves(c.a)+leaves(c.b)

def encode(c):
    if isinstance(c,Element):return{'real':[[list(map(int,m)),str(v)]for m,v in sorted(c.real.to_dict().items())],'imag':[[list(map(int,m)),str(v)]for m,v in sorted(c.imag.to_dict().items())],'den':[[list(map(int,m)),str(v)]for m,v in sorted(c.den.to_dict().items())]}
    return[encode(c.a),encode(c.b)]


def primitive(row,B,trace=None):
    if not row:return row,B.one
    old=[a for c in row.values()for a in leaves(c)];LCD=B.native.polynomial_one
    def clear_bound(p):
        data=p.to_dict();assert len(data)<=100000 and all(max(m)<=24000 for m in data),'integerclearingdegree24000';assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in data.values()),'integerclearing40000bit';return p
    for a in old:LCD=clear_bound(LCD*(a.den//LCD.gcd(a.den)))
    polys=[];g=B.native.polynomial_zero
    for a in old:
        quotient=LCD//a.den;assert quotient*a.den==LCD
        for p in[a.real,a.imag]:
            q=clear_bound(p*quotient);polys.append(q)
            if q:g=q if not g else g.gcd(q)
    assert g;scale=Element(B,GaussianMultivariateFraction(B.native,g,B.native.polynomial_zero,LCD));new=[]
    for i,a in enumerate(old):
        r,j=polys[2*i],polys[2*i+1];nr,nj=r//g,j//g;assert nr*g==r and nj*g==j;new.append(Element(B,GaussianMultivariateFraction(B.native,nr,nj,B.native.polynomial_one)))
    it=iter(new)
    def rebuild(c):
        if isinstance(c,Element):return next(it)
        return NativeQuadraticFraction(c.F,rebuild(c.a),rebuild(c.b))
    out={m:rebuild(c)for m,c in row.items()}
    if trace is not None:trace.append({'common_real_scalar':encode(scale),'coefficient_count':len(row)})
    return out,scale


def lift_base(F,B,c):
    if F is B:return c
    return NativeQuadraticFraction(F,lift_base(F.base,B,c),F.base.zero)


def inverse(c,B,F,trace=None):
    normalized,scale=primitive({0:c},B,trace);result=(F.one/normalized[0])*lift_base(F,B,B.one/scale)
    return result
