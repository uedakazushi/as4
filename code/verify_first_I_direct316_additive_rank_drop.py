"""Determine the rank-drop locus of the three native affine additive-parent rows."""
from functools import reduce
from math import prod

from flint import fmpq_mpoly_ctx

import first_I_ex311_ordinary_joint as source

S = fmpq_mpoly_ctx.get(('s','H','k','d'))
s,H,k,d = S.gens()
units = (s,H,k,d,s-1,H-1,k-1,k+1,k-2,k-3)


def primitive(f, gates=units):
    for g in gates:
        while f and not f%g:
            f //= g
    return f/f.leading_coefficient() if f else f


def tangent():
    x,y,u,A,C,K,a,c,_,D = source.R.gens()
    un = source.UNITS+(K-2,K-3)
    residual,_ = source.joint_phases()
    rows = [source.linear(source.normalize(residual[i].compose(x,y,u,A,C,K,a,c,2-K,D),un))
            for i in (10,15,19)]
    cf = [(-1)**h*source.determinant([r[:h]+r[h+1:4] for r in rows]) for h in range(4)]
    common = reduce(lambda a,b:a.gcd(b),cf)
    assert source.normalize(common,un)==source.O
    out = []
    for f in cf:
        f = f/common
        rows = [(m[2],m[3]+m[6],m[6],m[5],m[9],q) for m,q in f.to_dict().items()]
        umin = min(r[0] for r in rows)
        assert all(row[1]==rows[0][1] and (row[0]-umin)%2==0 for row in rows)
        out.append(primitive(S.from_dict({((n-umin)//2,h,kk,e):q for n,_,h,kk,e,q in rows})))
    return out


def substitute_d(f,n,den):
    degree = f.degrees()[3]
    return sum((q*s**i*H**j*k**l*n**m*den**(degree-m)
                for (i,j,l,m),q in f.to_dict().items()),S.constant(0))


def check():
    v = tangent()
    T = s*(H-1)*(k*k-1)*d-(s-1)*(k*k-2*k-1)
    assert v[0]-v[1] == -(k-2)*H*d*d*(s-H)*T
    assert primitive(substitute_d(v[3],(s-1)*(k*k-2*k-1),s*(H-1)*(k*k-1))) == 1
    closed = [f.compose(s,s,k,d) for f in v]
    assert all(not f%(s*d-1) for f in closed)
    fs = [primitive(f,units+(s*d-1,)) for f in closed]
    assert fs[3]==s*(k*k-1)*d+2*k
    assert primitive(substitute_d(fs[0],-2*k,s*(k*k-1))) == 1
    print('PASS first-form transverse additive tangent drops rank exactly when H=s and sd=1')


if __name__=='__main__':
    check()
