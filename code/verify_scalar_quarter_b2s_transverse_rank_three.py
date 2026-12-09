#!/usr/bin/env python3
"""Native characteristic-zero exclusion of the B2s finite transverse, two-sided rank-three locus."""
from functools import reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx, fmpq_poly

from scalar_quarter_b2s_transverse_centered import (
    D,H,U,V,adapted_pfaffian,det3,e,incidence,j,k,monic,one,ordinary,pfaffians,
    project,row_coefficients,s,six,strip,t,zero)


def verify_trace(constraints,kernel,pf):
    units = ordinary+(U,k,j)
    raw = project(pf(six),kernel)
    assert not raw%(U**2*k*j)
    rows = [row_coefficients(strip(project(constraints[n],kernel),units)) for n in (12,18)]
    rows.extend(row_coefficients(strip(project(pf(six+indices),kernel),units))
                for indices in ((9,11),(10,11),()))
    selected = [rows[i] for i in (0,2,3,4)]
    cofactors = [(-1)**i*det3(*(r for q,r in enumerate(selected) if q!=i)) for i in range(4)]
    content = reduce(lambda f,g:f.gcd(g),cofactors)
    relation = [f/content for f in cofactors]
    assert monic(relation[-1])==k+j+2
    assert all(not sum((v*r[c] for v,r in zip(relation,selected)),zero) for c in range(3))
    return rows


def verify_sextic(kernel,matrix,rows):
    def trace(f):
        return f.compose(U,V,H,D,s,t,e,k,-k-2)
    units = (U,e,k,k+2,k+1,k-1,k+3,t+1)
    real,imag = (trace(f) for f in adapted_pfaffian(matrix,kernel))
    g = t*t*e*((k+1)**2-2)-(t+1)*(e+1)**2*(k+1)**2
    assert strip(real**2+imag**2,units+(k*k+1,(k+2)**2+1,))==monic(g*g)
    rows = [[trace(f) for f in row] for row in rows]
    assert all(not det3(*rs)%g for rs in combinations(rows,3))
    assert not any(trace(v).compose(U,V,H,D,s,0*one,-one,k,j) for v in kernel)
    def minor(p,q):
        return strip(rows[p][0]*rows[q][1]-rows[p][1]*rows[q][0],units+(t,))
    assert minor(0,1)==monic((t+1)**2*k*(k+2)+1)
    assert minor(0,2)==monic((t+1)*e*k+1)
    num,den = (e-1)**2,2*e
    kn,kd = -2*one,e*e+1
    value = num*num*e*((kn+kd)**2-2*kd**2)-(num+den)*den*(e+1)**2*(kn+kd)**2
    sextic = fmpq_poly([3,6,21,4,21,6,3])
    assert value==-e*(e-1)**2*sum((c*e**i for i,c in enumerate(sextic)),zero)
    assert len(sextic.factor()[1])==1 and sextic.factor()[1][0][1]==1
    return sextic


def verify_last_field(kernel,matrix,row,sextic):
    ring = fmpq_mpoly_ctx.get(('m','E'))
    m,E = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    modulus = sum((c*E**i for i,c in enumerate(sextic)),z)
    def inv(f):
        assert f and f.degrees()[0]<=0
        p = fmpq_poly([f.to_dict().get((0,i),0) for i in range(f.degrees()[1]+1)])
        g,b,_ = p.xgcd(sextic)
        assert g==1
        return sum((c*E**i for i,c in enumerate(b)),z)
    K,T = -2*inv(E*E+1)%modulus,(E-1)**2*inv(2*E)%modulus
    def evaluate(f):
        return f.compose(*points)%modulus
    points = [z]*5+[T,E,K,-K-2]
    line = [evaluate(f) for f in kernel]
    c,v,w = [evaluate(f) for f in row]
    position = -(c+w*m)*inv(v)%modulus
    points = [m*f%modulus for f in line]+[position,T,E,K,-K-2]
    def lead(f):
        degree = f.degrees()[0]
        return ring.from_dict({(0,b):c for (a,b),c in f.to_dict().items() if a==degree})
    def rem(f,g):
        g = g*inv(lead(g))%modulus
        while f and f.degrees()[0]>=g.degrees()[0]:
            f = (f-lead(f)*m**(f.degrees()[0]-g.degrees()[0])*g)%modulus
        return f
    pf = pfaffians([[evaluate(f) for f in r] for r in matrix])
    a,b = (pf(six+indices)%modulus for indices in ((6,11),(6,7)))
    while b:
        a,b = b,rem(a,b)
    assert a.degrees()[0]==3 and not rem(pf(six)%modulus,a)


def main():
    constraints,kernel,matrix = incidence()
    rows = verify_trace(constraints,kernel,pfaffians(matrix))
    sextic = verify_sextic(kernel,matrix,rows)
    verify_last_field(kernel,matrix,rows[0],sextic)
    print('B2s difference, finite transverse ordinary rank three: trace and two-sided exclusion PASS')


if __name__=='__main__':
    main()
