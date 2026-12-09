#!/usr/bin/env python3
"""Exclude both ratio-curve crossings on the full nonreciprocal endpoint chart."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import resource
import signal

from flint import fmpq

from first_I_direct297_shift_endpoint_rows import ENDPOINT,phase_sources

A,B,V,X,z=ENDPOINT.gens()
ONE,ZERO=ENDPOINT.constant(1),ENDPOINT.constant(0)
MODULUS=z*z+2
CERT=Path(__file__).resolve().parents[1]/"certificates/first_I_strategy305_crossing_empty.json.gz"
DIGEST="f17a6e4db760dbec893b1d41a736db77621aef2c39f5209e7a1798a6b3b161e5"
k,j=1+z,1-z
c,d=k*k-1,j*j-1
qk,qj=c-2*k,d-2*j
num=(k*(d*X+B*qj)-V**3*j*(c*X+qk))%MODULUS
den=(k*(d*X+B*qj)-V*B*j*(c*X+qk))%MODULUS
UNITS=(B,V,X,A*A-4*B,V*V-A*V+B,X*X+A*X+B,2*X+A,X+V,X*V+B,
       X+1,X+B,V*V-B,num,den,(c*X+qk)%MODULUS,(d*X+B*qj)%MODULUS)


def mul(f,g):
    return (f*g)%MODULUS


def conjugate(f):
    return ENDPOINT.from_dict({m:(-1)**m[-1]*v for m,v in f.to_dict().items()})


def divide(f,u):
    opposite=conjugate(u)
    return divmod(mul(f,opposite),mul(u,opposite))


def monic(f):
    data=f.to_dict()
    m=max(t[:4] for t in data)
    a,b=data.get(m+(0,),0),data.get(m+(1,),0)
    return mul(f,(a-b*z)/(a*a+2*b*b))


def sources():
    out=[]
    for pair in phase_sources(("a1","a5",1,0,2)).values():
        for original in pair:
            value=original.compose(A,B,V,X,k)%MODULUS
            high=max(m[0]+m[1]+m[3] for m in value.monoms())
            top=value.degrees()[2]
            swapped=ENDPOINT.from_dict({(a,high-a-b-x,top-v,x,e):(-1)**e*t
                                        for (a,b,v,x,e),t in value.to_dict().items()})
            for f in (value,swapped):
                for u in UNITS:
                    while f:
                        q,r=divide(f,u)
                        if r:
                            break
                        f=q
                f=monic(f)
                if f not in out:
                    out.append(f)
    return out


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    data=CERT.read_bytes()
    assert hashlib.sha256(data).hexdigest()==DIGEST
    trace=json.loads(gzip.decompress(data))
    inputs=sources()
    assert len(inputs)==20 and len(trace)==161
    nodes=[]
    used=set()
    for op,parents,index,weights in trace:
        assert all(0<=j<len(nodes) for j in parents)
        if op=="input":
            value=inputs[index]
        elif op=="mul":
            value=nodes[parents[0]]*(A,B,V,X)[index]
        elif op=="div":
            used.add(index)
            value,remainder=divide(nodes[parents[0]],UNITS[index])
            assert not remainder and mul(value,UNITS[index])==nodes[parents[0]]
        else:
            assert op=="lin" and len(weights)==len(parents)
            value=sum((mul(nodes[j],fmpq(a)+fmpq(b)*z)
                       for j,(a,b) in zip(parents,weights)),ZERO)
        nodes.append(monic(value))
    assert nodes[-1]==ONE and used=={0,1,2,3,5,9,10,11,14}
    assert Counter(row[0] for row in trace)=={"input":19,"mul":27,"div":57,"lin":58}
    print("PASS. Both ratio-curve crossings on Aa!=1 are empty by 161 exact operations over Q(sqrt(-2)).")


if __name__=="__main__":
    main()
