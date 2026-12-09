#!/usr/bin/env python3
"""Audit the transfer of the equal-ratio plane identity to both qminus roots."""
import resource
import signal

from verify_first_I_strategy289_equal_reciprocal_dimension import (
    N,X,z,s,r,h,k,p,one,zero,qm,qp,units,
    sources,monic,strip,blocks,sub,distinct,generic_source,source_matrix,
)
from verify_first_I_strategy290_equal_reciprocal_qminus_open_empty import (
    physical,square_root_parts,reciprocal_root_parts,plane,check_identity,
)


def matching_at_qminus(linear,quadratic):
    assert strip(linear[1]%qm,units)==X-1
    line = strip(sub(linear[0]%qm,1,one),units)
    coeff = blocks(line,(0,))
    num,den = -coeff[0,],coeff[1,]
    assert strip(den,units)==s-r
    rows = distinct([strip(sub(sub(q%qm,1,one),0,num,den)%qm,units) for q in quadratic])
    first,last = rows[1],rows[5]
    a,b = first.derivative(2),last.derivative(2)
    assert not b%a
    relation = 2*r*(s-1)*(h-1)-(s-r*r)*(h+3)
    assert strip((last-(b//a)*first)%qm,units+(s-r,))==monic(relation)
    assert (r*num+(r+1)*den)%qm==-r*relation/4


def compare_matching_sources(linear,quadratic,data):
    # Reconstruct both generically-derived phase rows over QQ with qm never a divisor.
    a,b,den = -(r+1)*(k*k-1),2*r*(k*k-k-1),2*r*k
    def cramer(f):
        c = blocks(f,(0,1))
        deg = max(i+j for i,j in c)
        return sum((w*a**i*b**j*den**(deg-i-j) for (i,j),w in c.items()),zero)
    c = blocks(cramer(linear[0]),(5,))
    g = c[0,].gcd(c[1,])
    assert strip(g,units)==one
    numH,denH = -c[0,]//g,c[1,]//g
    out = []
    for f in quadratic[:2]:
        q = strip(sub(cramer(f),5,numH,denH),units+(numH,denH))
        q = sub(q,3,r*(h-r),r*h-1)
        out.append(strip(q,(r,r-1,r+1,k,k-1,k+1,qp,h,z)))
    rn,rd,constant,slope = data
    assert out==[constant+z*slope,rd*(r*r+1)-rn*r]
    assert (k**3-3*k*k+k-1).gcd(qm).is_constant()


def check_plane_valuations(data,raw):
    # No step in the physical source or p-reduction divides by qm.
    # Check the literal numerators just before the last list of allowed divisors.
    rn,rd,constant,slope = data
    g = constant//((r-1)**2*(r+1))
    slopes = blocks(slope,(4,))
    zn,zd = -g*(rn-2*rd),slopes[2,]*rn+slopes[1,]*rd
    common = zn.gcd(zd)
    assert strip(common,(h,k,k-1,k+1))==one
    zn,zd = zn//common,zd//common
    hn,hd = qp+3*h*(k*k-1),qp-h*(k*k-1)
    for f in raw:
        v = strip(f,units+(r+1,z))
        v = strip(sub(v,3,r*(h-r),r*h-1),(r-1,r+1,k,k-1,k+1,s,r,h*r-1))
        for component in square_root_parts(v,hn,hd):
            component = strip(component,(r-1,r+1,k,k-1,k+1,qp,r,h*r-1,hn,hd,h+1,h))
            fz = sub(component,2,(r+1)*zn,zd)
            polynomials = reciprocal_root_parts(fz,rn,rd)
            assert all(q%qm for q in polynomials)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    linear,quadratic = sources()
    matching_at_qminus(linear,quadratic)
    data = generic_source(linear,quadratic)
    compare_matching_sources(linear,quadratic,data)
    originals = source_matrix()
    q10 = physical(originals[10])
    raw = []
    for row in originals[:6]:
        q = physical(row)
        raw.append(q[0]*q10[1]-q[1]*q10[0])
    check_plane_valuations(data,raw)
    check_identity(plane(data,raw))
    print('PASS. Both qminus roots are excluded. Equal intrinsic ratios force Aa != 1.')


if __name__=='__main__':
    main()
