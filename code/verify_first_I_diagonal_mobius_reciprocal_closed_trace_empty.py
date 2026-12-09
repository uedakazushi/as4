"""Exclude both closed base points of the Mobius reciprocal trace over Q."""
from verify_first_I_diagonal_shifted_reciprocal_parents_empty import (
    polynomial_w, polynomial_x, specialize_field,
)
from verify_first_I_unrestricted_reciprocal_ratio_finite import (
    r,t,k,D,one,chart,fraction,pullback,joint_chart,projected_forms,
    trace_rows,coeff,reduce_open,original_data,restrict,
)


def trace_data():
    coords,units,_ = chart(k+1,k-1)
    nn,nd,sn,sd,ln,ld = coords
    rn,rd = fraction(ln-(1+r)*ld,ld)
    cn,cd = fraction(sn*(rn+rd*(r+1)*t),sd*r*rd)
    args = [(nn,nd),(rn,rd),(cn,cd),(sn,sd),(r,one),
            (sn,sd*r*r),(k,one),(k+1,k-1),(r*D,one)]
    joint = projected_forms()
    p,q = [reduce_open(pullback(joint_chart(joint[i]),args),units) for i in (1,5)]

    def minor(a,b):
        assert a.degrees()[1] == b.degrees()[1] == 1
        return reduce_open(a.subs({"t":0})*b.derivative(1)-b.subs({"t":0})*a.derivative(1),units)

    cubic,remainder = divmod(minor(p,q),k*k-2*k+3)
    assert not remainder and cubic.degrees()[0] == 3
    trace = next(v for v in trace_rows(cubic) if v.degrees()[0] == 1)
    numerator,denominator = -coeff(trace,0),coeff(trace,1)
    return coords,units,p,cubic,numerator,denominator,minor


def verify():
    coords,units,p,cubic,numerator,denominator,minor = trace_data()
    base = [f for f in units if f.degrees()[:2] == (0,0)]
    base += [k*k-2*k+3,k*k-2*k-1,D-1,D+1]
    reduced = reduce_open(denominator,base)
    projection = reduce_open(reduced.resultant(numerator,3),base)
    factors = [h for h,_ in projection.factor()[1]]
    assert sorted(h.degrees()[2] for h in factors) == [10,34]

    rows,_ = original_data()
    b0,a0 = restrict(rows[10],coords)
    assert reduce_open(a0,units) == one
    b1,a1 = restrict(rows[1],coords)
    physical = reduce_open(a0*b1-b0*a1,units)
    second = minor(p,physical)
    for h in factors:
        field = specialize_field(h)
        scale = field.gcd(polynomial_w(reduced,field),polynomial_w(numerator,field))
        assert len(scale) == 2
        value = -scale[0]
        roots = polynomial_x(cubic,field,value)
        for gate in (r,r-1,r+1):
            roots = field.sat(roots,polynomial_x(gate,field,value))
        assert len(roots) == 3
        assert len(field.gcd(roots,polynomial_x(second,field,value))) == 1
    print("PASS Mobius reciprocal closed trace empty: degree 10 and 34 fields, native cubic and Q1/Q10")


if __name__ == "__main__":
    verify()
