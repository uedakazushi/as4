#!/usr/bin/env python3
"""Exclude delta=-uA for equal intrinsic ratios and Aa=1 by the two reflected roots."""
from collections import defaultdict
from functools import reduce
import resource
import signal

from verify_first_I_strategy288_equal_parent_scale_empty import (
    Q,R,N,X,y,s,r,k,one,zero,physical_units,monic,strip,coefficient_blocks,
    root_chart,difference_chart,even_powers,reciprocal,projected_forms,COLUMNS,source_matrix,
)

qm = k*k-2*k-1
gold = k*k+k-1
slope_s = r*(k*k+2*k-1)-(k*k-1)
numerator_s = r*(k*k+2*k-1)-r*r*(k*k-1)
F = slope_s*s-numerator_s


def rational_sub(f,index,numerator,denominator=one):
    if not f:
        return f
    parts = coefficient_blocks(f,(index,))
    deg = max(t[0] for t in parts)
    return sum((p*numerator**i*denominator**(deg-i) for (i,),p in parts.items()),zero)


def linear_matching():
    n,u,A,C,K,a,c,j = Q.gens()
    E = n*u*A-n*A*A+(u*u-1)*A*C+u*A**3-1
    B = n*u*u*A*a-n*u*A-u*u*A*C+(u*u-1)*A*c+u*u*C*a+u*u-u*A*A*a
    physical = projected_forms()[0]
    rows = root_chart([(2*u*u*K*E,-(K*K-1)*B),(physical[0],-physical[1])])
    rows = [difference_chart(q) for q in rows]
    assert all(set(coefficient_blocks(q,(0,1)))<={(0,0),(1,0),(0,1)} for q in rows)
    # Both (N,X) and (-N,-1-X) solve the affine rows.
    val = rows[0].compose(zero,-one/2,y,s,r,k)
    assert strip(val)==monic(F)
    assert strip(F.compose(N,X,y,s,one,k))==one
    determinant = rows[0].derivative(0)*rows[1].derivative(1)-rows[0].derivative(1)*rows[1].derivative(0)
    assert strip(determinant)==monic((r-1)*qm)
    assert not rows[0].derivative(0)%qm
    assert strip(rows[0].derivative(1)%qm,physical_units+(s-r*r,))==one
    assert F%qm==2*k*(2*s*r-s+r*r-2*r)
    assert F%gold==k*(r+1)*(s-r)


def physical_row(row):
    terms = defaultdict(int)
    for (a,b,c,e),p in zip(COLUMNS,row):
        if a:
            continue
        # (x0,x1,x2,beta)=(0,-1,y,1), A=r/u, C=X/u.
        for (m,h,A,C,K),v in p.to_dict().items():
            terms[m,C,c,h-A-C,A,K] += (-1)**b*v
    return even_powers(terms)


def derivatives():
    native = source_matrix()
    ten = coefficient_blocks(physical_row(native[10]),(2,))
    numerator,denominator = -ten[0,],ten[1,]
    units = physical_units+(s-r*r,)
    assert strip(denominator,units)==one
    result = []
    for row in native[:6]:
        reduced = strip(rational_sub(physical_row(row),2,numerator,denominator),units)
        assert reduced.degrees()[1]<=2
        at_midpoint = reduced.derivative(1).compose(N,-r-1,y,s,r,k)
        assert at_midpoint.degrees()[0]<=1
        result.append(at_midpoint)
    return result


def poly_gcd(polys):
    return monic(reduce(lambda a,b:a.gcd(b),polys))


def norm(p,modulus,conjugate):
    return (p*p.compose(N,X,y,s,r,conjugate))%modulus


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    linear_matching()
    eqs = derivatives()
    units = physical_units+(r-1,r+1,s-r*r)
    # At r=+-1 the fixed n would be 3 or -1. At slope_s=0, F gives r^2=1.
    assert numerator_s-slope_s==(1-r*r)*(k*k-1)
    eqs_gen = [strip(rational_sub(rational_sub(q,0,r*r+r+1,r),3,numerator_s,slope_s),
                     units+(slope_s,)) for q in eqs]
    eliminants = [eqs_gen[0].resultant(q,4) for q in eqs_gen[1:]]
    assert strip(poly_gcd(eliminants),units)==gold**2
    closed = [strip(rational_sub(rational_sub(q,0,r*r+r+1,r)%gold,3,r)%gold,units) for q in eqs]
    assert poly_gcd([norm(q,gold,-1-k) for q in closed])==one
    # At qm=0, F gives s=r(2-r)/(2r-1); r=+-1 forces s=1.
    singular = [strip(rational_sub(q%qm,3,r*(2-r),2*r-1)%qm,units+(2*r-1,)) for q in eqs]
    linear = [coefficient_blocks(q,(0,)) for q in singular]
    minors = [(linear[0][0,]*p[1,]-linear[0][1,]*p[0,])%qm for p in linear[1:]]
    assert strip(poly_gcd([norm(q,qm,2-k) for q in minors]),units)==one
    print('PASS. Equal ratios, Aa=1 and delta=-uA are empty, including the qminus values.')


if __name__=='__main__':
    main()
