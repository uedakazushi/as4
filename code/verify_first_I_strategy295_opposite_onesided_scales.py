#!/usr/bin/env python3
"""Exclude both Cayley scales for opposite one-sided nil parents outside Aa=1."""
from collections import defaultdict
from math import gcd,lcm
from pathlib import Path
import gzip
import hashlib
import json
import resource
import signal

from verify_first_I_strategy294_mobius_parent_chart import (
    R,n,L,l,s,r,H,k,d,one,zero,strip,coeffs,monic,parent_vector,equations,
)

CERT=Path(__file__).resolve().parents[1]/'certificates/first_I_strategy295_opposite_onesided_scales.json.gz'
SHA='af493cc285f47c21ac91a46dc3fb4824cfa287ced582c9eb4d0275358f15cc5e'
number=k*k+1


def cayley(f):
    A=max(m[4]+m[7] for m in f.monoms())
    B,T=f.degrees()[5],f.degrees()[3]
    return sum((v*(s+1)**t*(1-s)**(T-t)*(r+1)**a*(r-1)**(A-a-j)
                *(H+1)**b*(H-1)**(B-b+j)*k**K*d**j
                for (_,_,_,t,a,b,K,j),v in f.to_dict().items()),zero)


def invariant_rows(f):
    q=strip(cayley(f),(s-1,s+1,r-1,r+1,H-1,H+1,H-r,H+r,d))
    table={}
    for (_,_,_,t,a,b,K,j),v in q.to_dict().items():
        key=a+b+t,t,K,j
        table[key]=table.get(key,zero)+v*(1+H)**a*(1-H)**b/2**(a+b)
    result=[]
    for parity in (0,1):
        row=sum((v*n**(m//2)*s**t*k**K*d**j for (m,t,K,j),v in table.items() if m%2==parity),zero)
        if row:
            result.append(strip(row,(n,H,d,k,k-1,k+1)))
    return result


def primitive(f):
    den=lcm(*(int(v.q) for v in f.coeffs()))
    val=f*den
    content=gcd(*(abs(int(v)) for v in val.coeffs()))
    return val/content


def specialized(forms,sign):
    # S exchanges the marked nils, k goes to -k and t,w change signs.
    out=[]
    for q in forms:
        q=(q%number).compose(n,L,l,k*s,r,k*H,k,R.constant(sign))%number
        for v in coeffs(q,(6,)).values():
            q0=strip(v,(n,H,s,k))
            table={}
            for m,c in q0.to_dict().items():
                # Y=U*t, and both Y and t are units.
                key=m[0],m[3]-m[0],m[5]
                table[key]=c
            lows=[min(m[i] for m in table) for i in range(3)]
            f=R.from_dict({(a-lows[0],0,0,b-lows[1],0,c-lows[2],0,0):v
                           for (a,b,c),v in table.items()})
            f=primitive(f)
            if f not in out:
                out.append(f)
    return out


def check_scale(eqs,weights,sign):
    assert len(eqs)==6
    Y,t,w=n,s,H
    if sign==-1:
        targets=[Y*t*w**5*(Y*t+1)**3]
    else:
        targets=[Y*t*(Y*t+1)**2*q for q in [4*w*w-w+4,4*t+2*w+1,33*Y+t*(80*w-148)]]
    assert len(targets)==len(weights)
    for target,(den,ws) in zip(targets,weights):
        coefficients=[zero for f in eqs]
        for (i,(a,b,c)),num in ws:
            coefficients[i]+=int(num)*Y**a*t**b*w**c
        assert sum((f*g for f,g in zip(eqs,coefficients)),zero)==int(den)*primitive(target)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    data=CERT.read_bytes()
    assert hashlib.sha256(data).hexdigest()==SHA
    certificates=json.loads(gzip.decompress(data))
    vector=parent_vector()
    forms=[]
    for q in equations(vector):
        for f in invariant_rows(q):
            if f not in forms:
                forms.append(f)
    for sign in (-1,1):
        check_scale(specialized(forms,sign),certificates[str(sign)],sign)

    # Evaluate the genuine Cramer denominator in Q[k,w,A] at the three necessary equations.
    t=-(2*H+1)/4
    den=cayley(vector[3])
    den=den.compose(n,L,l,r*k*t,r*(1+k*H)/2,r*(1-k*H)/2,k,one)%number
    den=den%(r*r-(148-80*H)/33)
    assert not (den%(4*H*H-H+4))%number
    print('PASS. Neither endpoint scale V=+1 nor V=-1 is possible for the opposite one-sided pair outside Aa=1.')


if __name__=='__main__':
    main()
