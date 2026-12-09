#!/usr/bin/env python3
"""Exclude the three boundary slopes and the pole of q off the diagonal."""
import hashlib
import math
import resource
import signal
from functools import lru_cache

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_infinity_parent_dimension_one import CERT, KV, PRIME

PIN='4f730ee4db230fd3cf93e436fbc1f6a3302bdbdffe8a8d75af3619f5b91d8073'


def primitive(f):
    scale=math.gcd(*(int(z) for z in f.coeffs()))
    assert scale and all(z.denominator==1 for z in f.coeffs())
    return f/scale


def strip(f,factors):
    orders=[]
    for g in factors:
        e=0
        while f and not f%g:
            f=f//g
            e+=1
        orders.append(e)
    return f,orders


def residue(f,var):
    ds=int(f.degrees()[var])
    d=[0]*(ds+1)
    for m,z in f.to_dict().items():
        assert not any(e for j,e in enumerate(m) if j not in (var,3))
        v=int(z.numerator)*pow(int(z.denominator),-1,PRIME)*pow(KV,m[3],PRIME)
        d[m[var]]=(d[m[var]]+v)%PRIME
    out=nmod_poly(d,PRIME)
    assert out.degree()==ds
    return out


def check():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    assert hashlib.sha256((ROOT/CERT).read_bytes()).hexdigest()==PIN
    ctx=fmpq_mpoly_ctx.get(('s','r','t','k'))
    s,r,t,k=ctx.gens()
    qs=[fmpq_mpoly(entry,ctx) for entry in archive(CERT)['normalized_top_forms']]
    gates=(s,r,s-1,s+1,r-1,s-r)
    F=k*k+2*k-1
    for numerator,denominator in ((ctx.constant(0),ctx.constant(1)),
                                  (-ctx.constant(1),ctx.constant(1)),(r-s,s-1)):
        forms=[]
        for q in qs:
            deg=int(q.degrees()[2])
            @lru_cache(None)
            def mon(a,b,c,d):
                return s**a*r**b*numerator**c*denominator**(deg-c)*k**d
            value=sum((z*mon(*m) for m,z in q.to_dict().items()),ctx.constant(0))
            f,orders=strip(value,gates)
            assert f and f*math.prod(g**a for g,a in zip(gates,orders))==value
            forms.append(primitive(f))
        if not numerator:
            for f,degree in zip(forms,(3,4,5)):
                assert {m[0]+m[1] for m in f.to_dict()}=={degree}
            pair=[residue(f.subs({'r':1}),0) for f in forms[:2]]
        else:
            pair=[]
            for other in forms[1:]:
                # The Sylvester determinant over Q[s,r,k] specializes to K.
                z=forms[0].resultant(other,0)
                z=primitive(z%F)
                h,orders=strip(z,(r,r-1))
                assert h*r**orders[0]*(r-1)**orders[1]==z
                assert all(2*m[0]+m[1]+m[2]<=100 for m in z.to_dict())
                pair.append(residue(h,1))
        resultant=int(pair[0].resultant(pair[1]))
        assert resultant
        print('PASS slope',str(numerator),'/',str(denominator),[f.degree() for f in pair],resultant)
    signal.alarm(0)


if __name__=='__main__':
    check()
