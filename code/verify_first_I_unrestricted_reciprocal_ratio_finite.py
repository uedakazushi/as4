"""Only finitely many (k,D) are possible on either reciprocal-parent branch."""
from functools import cache

from verify_first_I_diagonal_direct294_two_ratio_curves import chart as joint_chart
from verify_first_I_strategy279_joint_nil_phase import projected_forms
from verify_first_I_unrestricted_reciprocal_parent_curve import (
    RING,r,t,k,D,one,zero,chart,fraction,restrict,reduce_open,original_data,
)


def pullback(poly, assignments):
    degrees = poly.degrees()

    @cache
    def power(i, exp):
        a,b = assignments[i]
        return a**exp*b**(degrees[i]-exp)

    def grouped(terms, i):
        if i == len(degrees):
            return RING.constant(terms[0][1])
        pieces = {}
        for monomial,coeff in terms:
            pieces.setdefault(monomial[i],[]).append((monomial,coeff))
        return sum((power(i,exp)*grouped(group,i+1) for exp,group in pieces.items()),zero)

    return grouped(list(poly.to_dict().items()),0)


@cache
def lucas(deg):
    if deg == 0:
        return 2*one,zero
    if deg == 1:
        return r,one
    u,v = lucas(deg-1)
    x,y = lucas(deg-2)
    return r*u-x,r*v-y


def trace_rows(poly):
    # The first polynomial variable now denotes z=r+1/r.
    degree = poly.degrees()[0]
    if degree%2:
        poly *= r+1
        degree += 1
    half = degree//2
    blocks = {}
    for (i,j,e,v),coeff in poly.to_dict().items():
        blocks.setdefault(i,{})[(0,j,e,v)] = coeff
    first,second = zero,zero
    for i,terms in blocks.items():
        a,b = lucas(abs(i-half))
        q = RING.from_dict(terms)
        first += a*q
        second += (1 if i>half else -1)*b*q
    return [reduce_open(q,[r+2,r-2]) for q in (first,second)]


def coeff(poly,degree):
    return RING.from_dict({(0,j,e,v):a for (i,j,e,v),a in poly.to_dict().items() if i==degree})


def value_at_trace(poly, numerator, denominator):
    degree = poly.degrees()[0]
    return sum((coeff(poly,i)*numerator**i*denominator**(degree-i) for i in range(degree+1)),zero)


def scaled_trace_units(units, numerator, denominator):
    factors = [q for q in units if q.degrees()[0]==0]
    factors.extend(q for q,_ in denominator.factor()[1])

    def collect(value):
        value = reduce_open(value,factors)
        assert value
        factors.extend(q for q,_ in value.factor()[1] if q not in factors)

    for gate in units:
        degree = gate.degrees()[0]
        if not degree:
            continue
        rev = RING.from_dict({(degree-i,j,e,v):a for (i,j,e,v),a in gate.to_dict().items()})
        trace = trace_rows(gate*rev)[0]
        collect(value_at_trace(trace,numerator,denominator))
    collect(numerator+2*denominator)
    collect(numerator-2*denominator)
    return factors


def test_branch(rows, joint, shifted):
    j,bj = (2-k,one) if shifted else (k+1,k-1)
    coords,units,_ = chart(j,bj)
    nn,nd,sn,sd,ln,ld = coords
    rn,rd = fraction(ln-(1+r)*ld,ld)
    cn,cd = fraction(sn*(rn+rd*(r+1)*t),sd*r*rd)
    args = [(nn,nd),(rn,rd),(cn,cd),(sn,sd),(r,one),
            (sn,sd*r*r),(k,one),(j,bj),(r*D,one)]
    take = (1,4) if shifted else (1,5)
    p,q = [reduce_open(pullback(joint_chart(joint[i]),args),units) for i in take]
    assert p.degrees()[1] == q.degrees()[1] == 1
    joint_minor = reduce_open(p.subs({"t":0})*q.derivative(1)-q.subs({"t":0})*p.derivative(1),units)
    if not shifted:
        overlap = k*k-2*k+3
        joint_minor,remainder = divmod(joint_minor,overlap)
        assert not remainder
    trace = next(v for v in trace_rows(joint_minor) if v.degrees()[0]==1)
    numerator,denominator = -coeff(trace,0),coeff(trace,1)
    assert numerator.gcd(denominator).is_constant()
    factors = scaled_trace_units(units,numerator,denominator)

    pivot0,pivot1 = restrict(rows[10],coords)
    assert reduce_open(pivot1,units)==one
    residuals = []
    for row in rows[:2]:
        b,a = restrict(row,coords)
        residuals.append(reduce_open(pivot1*b-pivot0*a,units))
    u,v = residuals
    physical = reduce_open(u.subs({"t":0})*v.derivative(1)-v.subs({"t":0})*u.derivative(1),units)
    necessary = [reduce_open(value_at_trace(f,numerator,denominator),factors) for f in trace_rows(physical)]
    assert all(f and f.degrees()[:2] == (0,0) for f in necessary)
    assert necessary[0].gcd(necessary[1]).is_constant()


def main():
    rows,_ = original_data()
    joint = projected_forms()
    for shifted in (True, False):
        test_branch(rows,joint,shifted)
    print("PASS. All reciprocal-parent scales and intrinsic ratios lie in a finite set on the two curves.")


if __name__ == "__main__":
    main()
