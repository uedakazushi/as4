#!/usr/bin/env python3
"""The first two v-jets of the actual m-resultant on the fixed q chart."""
import signal
from first_I_qplus_fixed_invariant_q_source import actual_rows


def check():
    (f,g),_,coefficient,_=actual_rows((1,3))
    s,r,q,v,m,k=f.context().gens()
    field=k*k+2*k-1
    for row in (f,g):
        assert row.degrees()[4]==2
        assert [coefficient(row,4,j).degrees()[3] for j in range(3)]==[3,5,6]

    def truncate(a):
        return a%(v**3)

    def product(a,b):
        return truncate((a*b)%field)

    def minor(a,b,c,d):
        return product(a,b)-product(c,d)

    a,b,c=[truncate(coefficient(f,4,j)) for j in range(3)]
    d,e,h=[truncate(coefficient(g,4,j)) for j in range(3)]
    # For f=a+b*m+c*m^2, g=d+e*m+h*m^2, this is the 4x4 Sylvester determinant.
    mid=minor(c,d,a,h)
    result=product(mid,mid)-product(minor(c,e,b,h),minor(b,d,a,e))
    fact=r**4*(r-1)**4*s**4*(s-r)**4*(s-r*r)**4*(s+1)**6*(s-1)**6*q**14
    assert result==v*v*fact*(13452*k-5572)
    assert all(2*a+b+d<=100 for a,b,c,d,e,h in result.to_dict())
    signal.alarm(0)
    print('PASS fixed (s,r,q) degree-17 monic inverse-v cover and Sylvester length bound')


if __name__=='__main__':
    check()
