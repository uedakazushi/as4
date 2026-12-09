#!/usr/bin/env python3
"""Bound all fixed-v fibers by projecting two actual quadratic m-equations."""
import signal

from flint import nmod_poly
from first_I_qplus_fixed_invariant_q_source import actual_rows


def check():
    ids=(1,2,5,10)
    forms,strip,coefficient,_=actual_rows(ids)
    rows=dict(zip(ids,forms))
    A=forms[0].context()
    s,r,q,v,m,k=A.gens()
    zero=A.constant(0)
    field=k*k+2*k-1
    gates=[s,r,s-1,s+1,r-1,s-r,s-r*r]
    for f in forms:
        for j in range(3):
            terms=coefficient(f,4,j).to_dict()
            assert min(a[2] for a in terms)>=2-j and max(a[2] for a in terms)<=5

    def highest(f,g,depth):
        # Compute the first depth+1 coefficients after q reversal to degree 20.
        def coefficients(f):
            return [[coefficient(coefficient(f,4,j),2,5-i) for i in range(depth+1)] for j in range(3)]
        def product(x,y):
            out=[sum((x[i]*y[j-i] for i in range(j+1)),zero)%field for j in range(depth+1)]
            assert sum(len(z) for z in out)<100000
            return out
        def sub(x,y):
            return [a-b for a,b in zip(x,y)]
        def minor(a,b,c,d):
            return sub(product(a,b),product(c,d))
        a,b,c=coefficients(f)
        d,e,h=coefficients(g)
        middle=minor(c,d,a,h)
        result=sub(product(middle,middle),product(minor(c,e,b,h),minor(b,d,a,e)))
        assert not any(result[:-1]) and result[-1]
        return result[-1]

    top=highest(rows[1],rows[2],4)
    unit=s**6*r**4*(s-1)**6*(s+1)**4*(r-1)**4*(s-r)**4*(s-r*r)**4*v**2*(v+1)**2*(v-1)**8
    rest,remainder=divmod(top,unit)
    assert not remainder
    assert strip(rest,[])==((29-70*k)*(v+k)*(v+k*k))%field
    prime=65537
    for value,witness in ((-k,17554),(-k*k,24617)):
        special={i:g.compose(s,r,q,value,m,k)%field for i,g in rows.items()}
        edges=[strip(highest(special[i],special[j],5),gates+[r+1]) for i,j in ((1,2),(1,10),(2,5))]
        assert [tuple(z.degrees()[:2]) for z in edges]==[(7,6),(8,9),(8,6)]
        reductions=[]
        for g,degree in zip(edges[1:],(19,20)):
            z=edges[0].resultant(g,0)%field
            assert z and z.degrees()[1]<=100
            h=strip(z,[r,r-1,r+1])
            assert h.degrees()[1]==degree
            vals=[0]*(degree+1)
            for (a,b,c,d,e,j),z in h.to_dict().items():
                assert a==c==d==e==0
                val=int(z.numerator)*pow(int(z.denominator),-1,prime)*pow(4079,j,prime)
                vals[b]=(vals[b]+val)%prime
            p=nmod_poly(vals,prime)
            assert p.degree()==degree
            reductions.append(p)
        assert int(reductions[0].resultant(reductions[1]))==witness
    signal.alarm(0)
    print('PASS fixed (s,r,v) joint length at most 12; both exceptional v fibers at most 11')


if __name__=='__main__':
    check()
