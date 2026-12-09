#!/usr/bin/env python3
"""Quaternion coefficient algebra for the three canonical anticommutator relations."""
from itertools import product
import sympy as s


def main():
    a,b,c = s.symbols('a b c')
    diag = [1,-b*c,-c*a,-a*b]
    cross = {(2,3):(1,-a),(3,1):(2,-b),(1,2):(3,-c)}
    def mul(x,y):
        if x==0 or y==0:
            return x+y,1
        if x==y:
            return 0,diag[x]
        if (x,y) in cross:
            return cross[x,y]
        n,h = cross[y,x]
        return n,-h
    for x,y,z in product(range(4),repeat=3):
        l,v = mul(x,y)
        r,w = mul(y,z)
        ll,p = mul(l,z)
        rr,q = mul(x,r)
        assert ll==rr and s.expand(v*p-w*q)==0
    assert [mul(i,i)[1] for i in range(1,4)]==[-b*c,-c*a,-a*b]
    expected = {(0,0):(0,1),(0,1):(1,1),(1,0):(1,1),(2,3):(1,-a),(3,2):(1,a)}
    assert all(mul(*pair)==value for pair,value in expected.items())
    print('All 64 quaternion associativities and native square coefficients PASS, including zero parameters')


if __name__=='__main__':
    main()
