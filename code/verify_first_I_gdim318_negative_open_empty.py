#!/usr/bin/env python3
"""Exclude the final negative intrinsic parent on the ordinary 3i slope chart over Q."""
import gzip
import hashlib
import itertools
import json
import resource
import signal
from pathlib import Path

from flint import fmpq,fmpq_mpoly_ctx
from first_I_gdim316_negative_reduction import (
    J,ONE,T,X,Y,Z,ZERO,invariant_ring,linear_forms,monic,ordinary,params,r,s,scale,substitute,w,
)
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric

CERT=Path(__file__).resolve().parents[1]/'certificates/first_I_gdim318_negative_open_unit.json.gz'
UNITS=(s,r,r-1,s-r,s-1,T)


def fraction(numerator,denominator):
    g=numerator.gcd(denominator)
    return numerator/g,denominator/g


def open_graph():
    # Replace old (X,Y,Z) by
    # 1/(sr)+D*x, −(s+r)/(sr)+D*(1/s−s*x), −s−1+D*z.
    # Temporary ring letters Y,X,Z now denote D,x,z respectively.
    images=[(s,ONE),(r,ONE),(J,ONE),(T,ONE),((1+Y*X*s*r),s*r),
            (-s-r+(1-s*s*X)*r*Y,s*r),(-s-1+Y*Z,ONE),(w,ONE)]
    only_units=UNITS+(J,J-1,J+1)
    forms=[monic(substitute(f,images,ZERO)/Y,only_units) for f in linear_forms()[:2]]
    n3=[(q,ONE) for q in invariant_ring.gens()];n3[2]=(3*ONE,ONE)
    f,g=[monic(substitute(z,n3,ZERO),UNITS) for z in forms]
    a,b,c,d=f.derivative(4),f.derivative(6),g.derivative(4),g.derivative(6)
    e,k=a*X+b*Z-f,c*X+d*Z-g
    assert not any(z.degrees()[4] or z.degrees()[6] for z in [a,b,c,d,e,k])
    det=a*d-b*c
    assert monic(det,UNITS)==1
    xn,xd=fraction(e*d-k*b,det);zn,zd=fraction(a*k-c*e,det)
    assert monic(xd,UNITS)==monic(zd,UNITS)==1
    xnum=xd+Y*xn*s*r;ynum=(-s-r+r*Y)*xd-r*s*s*Y*xn
    zdirect=(-s-1)*zd+Y*zn
    mapping=[(s,ONE),(r,ONE),(3*ONE,ONE),(T,ONE),fraction(xnum,s*r*xd),
             fraction(ynum,s*r*xd),fraction(zdirect,zd),(w,ONE)]
    return mapping,monic(xnum,UNITS)


def necessary_polynomials():
    mapping,nonzero_X=open_graph()
    S,lift,phase,rows,q,raw_units=ordinary()
    first=[rows[1],rows[8]]+[original_quadric(i,phase,lift,params)for i in (1,3,4,2,0,5)]
    units=UNITS+(Y,nonzero_X)
    after=[monic(substitute(scale(monic(f,raw_units)),mapping,ZERO),units) for f in first]
    assert all(f.degrees()[7]==1 for f in after)
    # Cross products require no condition on either leading coefficient.
    u0=after[0]
    linear=[monic(u0.derivative(7)*f-f.derivative(7)*u0,units) for f in after[1:]]
    assert all(f.degrees()[5]==1 and f.degrees()[7]==0 for f in linear)
    origins=[monic(f*g.derivative(5)-g*f.derivative(5),units)for f,g in itertools.combinations(linear,2)]
    assert len(origins)==21 and all(f for f in origins)
    small=fmpq_mpoly_ctx.get(('s','r','T'))
    result=[]
    for f in origins:
        assert all(not f.degrees()[i] for i in (2,4,5,6,7))
        result.append(small.from_dict({(m[0],m[1],m[3]):q for m,q in f.to_dict().items()}))
    return small,result


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    small,raw=necessary_polynomials()
    s,r,T=small.gens();units=[s,r,T,s-1,r-1,s-r]
    byts=CERT.read_bytes()
    assert hashlib.sha256(byts).hexdigest()=='744dbc49b796938f57574d1495204b4f0e458b6837dbcec04435171b9216d3f1'
    nodes=[]
    for op,parents,index,weight in json.loads(gzip.decompress(byts)):
        assert all(0<=j<len(nodes) for j in parents)
        if op=='input':
            f=raw[index]
        elif op=='mul':
            f=nodes[parents[0]]*(s,r,T)[index]
        elif op=='div':
            f,remain=divmod(nodes[parents[0]],units[index])
            assert not remain
        else:
            assert op=='lin' and len(parents)==len(weight)
            f=sum((fmpq(v)*nodes[j] for j,v in zip(parents,weight)),small.constant(0))
        assert f
        nodes.append(monic(f))
    assert len(nodes)==386 and nodes[-1]==1
    signal.alarm(0)
    print('PASS wrong-sign negative intrinsic parent globally excluded: final slope graph, 21 native 3-variable projections and 386 rational operations ending at one')


if __name__=='__main__':
    verify()
