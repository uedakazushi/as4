#!/usr/bin/env python3
"""The equal-ratio diagonal has a fixed ratio polynomial and a global four-parameter chart."""
from collections import defaultdict
from flint import fmpq_mpoly_ctx

from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms, reciprocal

R = fmpq_mpoly_ctx.get(('n','L','l','s','r','H','k','d'))
n,L,l,s,r,H,k,d = R.gens()
one,zero = R.constant(1),R.constant(0)
qm = k*k-2*k-1
units = (s,r,H,k,d,k-1,k+1,s-1,s+1,H-1,r-1,s-r*H,s-r*r*H)


def strip(f,gates=units):
    if f:
        for u in gates:
            while not f%u:
                f //= u
        f /= f.leading_coefficient()
    return f


def chart(pair):
    terms = defaultdict(int)
    for j,p in enumerate(pair):
        for (m,U,A,C,K,a,c,J),v in p.to_dict().items():
            terms[m,C,c,U-A-C-a-c,A+a,a,K+J,j] += v
    lowest = min(m[3] for m,v in terms.items() if v)
    assert all(not (m[3]-lowest)%2 for m,v in terms.items() if v)
    return R.from_dict({(n,L,l,(u-lowest)//2,r,H,k,d):v
                        for (n,L,l,u,r,H,k,d),v in terms.items() if v})


def rows():
    m,U,A,C,K,a,c,j = Q.gens()
    ee = m*U*A-m*A*A+(U*U-1)*A*C+U*A**3-1
    bb = m*U*U*A*a-m*U*A-U*U*A*C+(U*U-1)*A*c+U*U*C*a+U*U-U*A*A*a
    first = chart((2*U*U*K*ee,(K*K-1)*bb))
    second = chart((U*U*(j*j-1)*reciprocal(bb,2),2*j*reciprocal(ee,2)))
    native = chart(projected_forms()[0])
    E = n*r*(s-r)+(s-1)*r*L+r**3-s
    M = n*r-r*r-r-1
    c0 = k*k-1
    g = (c0*s*(r-1)*M*(1-H)*(d*(1-H)+s-1)
         +E*(s-H)*(c0*d*(1-H)+qm*(s-1)))
    return [strip(f) for f in [first,second,native,g]]


def linear_row(f):
    cols = [f.derivative(i) for i in range(3)]
    constant = f-sum((q*t for q,t in zip(cols,(n,L,l))),zero)
    assert all(q.degrees()[:3]==(0,0,0) or not q for q in [*cols,constant])
    return cols+[constant]


def det3(v):
    (a,b,c),(d,e,f),(g,h,i) = v
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def verify():
    affine = rows()
    matrix = [linear_row(f) for f in affine]
    def drop(m,j):
        return [row[:j]+row[j+1:] for row in m]
    det = sum(((-1)**j*q*det3(drop(matrix[1:],j)) for j,q in enumerate(matrix[0])),zero)
    assert strip(det)==(s-H)*qm
    # First two reciprocal rows and the unrestricted global graph, at the remaining roots.
    m = [linear_row(strip(affine[i]%qm)) for i in (0,1,3)]
    v = [(-1)**j*(det3(drop(m,j))%qm) for j in range(4)]
    denominator = v[3]
    D = s*s*(r-1)+H*(s-r*H)*d**3
    assert strip(denominator)==D
    bordered = (r*v[0]-(r*r+r+1)*denominator)%qm
    assert strip(bordered)==s-H
    print('PASS. Equal ratios imply k^2-2k-1=0. The remaining three-parent coefficient matrix is invertible.')


if __name__=='__main__':
    verify()
