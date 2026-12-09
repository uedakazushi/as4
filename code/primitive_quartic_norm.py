"""Exact primitive-coordinate norm elimination with unchanged bounds.

Field coordinates staydegree100/40000bits.LCM/common scalar factors are
scalar eliminants bounded atdegree1600/250000bits.The norm identity is
N(s*v)=s^8*N(v),and the inner quartic scalar contributes its fourthpower.
No oversized field-coordinate multiplication matrix is constructed.
"""
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_hi_quartic_coefficient_algebra import Element
from first_I_hi_native_quotient import field_bounds,encode_field


def scalar_bound(c):
    for p in[c.real,c.imag,c.den]:
        assert p.degrees()[0]<=1600,'scalar elimination degree1600 gate'
        assert all(abs(int(a.numerator)).bit_length()<=250000 and int(a.denominator).bit_length()<=250000 for a in p.to_dict().values()),'scalar elimination250000bit gate'
    return c


def primitive(B,coordinates):
    L=B.polynomial_one;G=B.polynomial_zero
    for c in coordinates:L=(L*c.den)//L.gcd(c.den);assert L.degrees()[0]<=1600
    cleared=[]
    for c in coordinates:
        scale=L//c.den;pair=[c.real*scale,c.imag*scale];cleared.append(pair)
        for p in pair:
            if p:G=p if not G else G.gcd(p)
    assert G
    new=[[p//G for p in pair]for pair in cleared];olddegree=max(int(p.degrees()[0])for c in coordinates for p in[c.real,c.imag,c.den]);degree=max(int(p.degrees()[0])for pair in new for p in pair)
    if degree>=olddegree or degree>100:return list(coordinates),B.one,{'olddegree':olddegree,'newdegree':olddegree,'scalar':encode_field(B.one)}
    scale=scalar_bound(GaussianMultivariateFraction(B,G,B.polynomial_zero,L));out=[GaussianMultivariateFraction(B,a,b,B.polynomial_one)for a,b in new]
    for c,original in zip(out,coordinates):field_bounds(c);assert scale*c==original
    return out,scale,{'olddegree':olddegree,'newdegree':degree,'scalar':encode_field(scale),'all_original_coordinate_scalings_exact':True}


def norm(F,value):
    Q=value.F;B=F.base;co,scale1,first=primitive(B,list(value.a.values)+list(value.b.values));v=NativeQuadraticFraction(Q,Element(F,co[:4]),Element(F,co[4:]));inner=v.norm();co2,scale2,second=primitive(B,list(inner.values));w=Element(F,co2);n=F.norm(w)
    def power(s,k):
        result=B.one
        for j in range(k):result=scalar_bound(result*s)
        return result
    n=scalar_bound(scalar_bound(n*power(scale1,8))*power(scale2,4))
    return n,{'outer_primitive_scaling':first,'inner_primitive_scaling':second,'norm_power_identity':'outer_scalar^8*inner_scalar^4*quartic_norm(primitive_inner)','all_old_field_and_scalar_gates_unchanged':True}
