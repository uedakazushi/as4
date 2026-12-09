#!/usr/bin/env python3
"""Exact bivariate unit identity, plus the exceptional cubic number-field fibre."""
from collections import defaultdict
import gzip
import hashlib
import json
from math import gcd,lcm
from pathlib import Path
import resource
import signal

from verify_first_I_strategy289_equal_reciprocal_dimension import (
    R,N,X,z,s,r,h,k,p,one,zero,qp,qm,units,monic,strip,sub,blocks,
    sources,generic_source,source_matrix,COLUMNS,
)

CERT = Path(__file__).resolve().parents[1]/'certificates/first_I_strategy290_equal_reciprocal_qminus_open.json.gz'
PIN = 'cba2ca31fa6a1c92a5455b66bc4fbd7217f4fa4017adfdf99b7a87f3a0c3f872'


def physical(row):
    # A=r/u and C=L/u. The homogeneous x0,x1,beta are s+r,(1-s²)p,(1-s²)(1-p).
    groups = defaultdict(dict)
    lowest = min(u-A-C for q in row for _,u,A,C,_ in q.to_dict())
    degree = max(n+C for q in row for n,_,_,C,_ in q.to_dict())
    for (a,b,c,e),q in zip(COLUMNS,row):
        for (n,u,A,C,K),v in q.to_dict().items():
            assert (u-A-C-lowest)%2==0
            groups[n,C,c,a,b,e][0,0,0,(u-A-C-lowest)//2,A,0,K,0] = v
    nv = 2*k*(r*r+r+1)-z*(r+1)*(k*k-1)
    lv = z*(k*k-k-1-k*p)-2*k*(r+1)
    out = [zero,zero]
    for (n,C,c,a,b,e),group in groups.items():
        out[c] += (R.from_dict(group)*nv**n*lv**C*(2*k)**(degree-n-C)*r**(degree-n)
                   *(s+r)**a*((1-s*s)*p)**b*((1-s*s)*(1-p))**e)
    common = out[0].gcd(out[1])
    assert strip(common,units)==one
    return [q//common for q in out]


def square_root_parts(f,num,den):
    ps = blocks(f,(7,))
    degree = max(t[0]//2 for t in ps)
    return [sum((v*num**(m//2)*den**(degree-m//2) for (m,),v in ps.items() if m%2==parity),zero)
            for parity in (0,1)]


def reciprocal_root_parts(f,trace_num,trace_den):
    cs = blocks(f,(4,))
    degree = max(t[0] for t in cs)
    # trace_den^j * r^j = a*r+b modulo r^2-(trace_num/trace_den)*r+1.
    a,b = zero,one
    linear = zero
    constant = cs.get((0,),zero)*trace_den**(degree-1)
    for m in range(1,degree+1):
        a,b = trace_num*a+trace_den*b,-trace_den*a
        assert not a%trace_den and not b%trace_den
        coefficient = cs.get((m,),zero)*trace_den**(degree-m)
        linear += coefficient*(a//trace_den)
        constant += coefficient*(b//trace_den)
    return linear,constant


def primitive(f):
    den = lcm(*(int(v.q) for v in f.coeffs()))
    poly = f*den
    content = gcd(*(abs(int(v)) for v in poly.coeffs()))
    return poly/content


def plane(data,raw):
    rn,rd,constant,slope = data
    assert not constant%((r-1)**2*(r+1))
    g = constant//((r-1)**2*(r+1))
    slopes = blocks(slope,(4,))
    zn,zd = -g*(rn-2*rd),slopes[2,]*rn+slopes[1,]*rd
    common = zn.gcd(zd)
    assert strip(common,(h,k,k-1,k+1))==one
    zn,zd = zn//common,zd//common
    hn,hd = qp+3*h*(k*k-1),qp-h*(k*k-1)
    gates = [h,k,k-1,k+1,h+1,rd,rn-2*rd,rn+2*rd,zd,h*k-1,qp,qm]
    factors = []
    for gate in gates:
        factors.extend(w for w,_ in gate.factor()[1] if w not in factors)
    polys = []
    for f in raw:
        f = strip(f,units+(r+1,z))
        q = strip(sub(f,3,r*(h-r),r*h-1),(r-1,r+1,k,k-1,k+1,s,r,h*r-1))
        for component in square_root_parts(q,hn,hd):
            component = strip(component,(r-1,r+1,k,k-1,k+1,qp,r,h*r-1,hn,hd,h+1,h))
            poly = sub(component,2,(r+1)*zn,zd)
            for coeff in reciprocal_root_parts(poly,rn,rd):
                v = primitive(strip(coeff,factors))
                assert v.degrees()[5]<=20 and v.degrees()[6]<=50 and len(v)<1200
                polys.append(v)
    return polys


def check_identity(polys):
    payload = CERT.read_bytes()
    assert hashlib.sha256(payload).hexdigest()==PIN
    source = json.loads(gzip.decompress(payload))
    den = int(source['denominator'])
    weights = [zero for q in polys]
    assert len(source['weights'])==609 and den>0
    for i,a,b,coefficient in source['weights']:
        assert a>=0 and b>=0
        weights[i] += int(coefficient)*h**a*k**b
    assert max(abs(int(q)).bit_length() for w in weights for q in w.coeffs())<=1135
    target = den*k**9*(k+1)**8*h**5*(h+1)**7*(h*k-1)**2
    assert sum((g*w for g,w in zip(polys,weights)),zero)==target


def special(data,native):
    rn,rd,_,_ = data
    prime = 65537
    K = 53143
    assert (K**3-3*K*K+K-1)%prime==0
    def inv(t):
        return pow(t%prime,-1,prime)
    def cv(a):
        return int(a.p)*inv(int(a.q))%prime
    roots = lambda t:[a for a in range(prime) if a*a%prime==t%prime]
    xx = inv(K)
    rv = cv(rn(0,0,0,0,0,xx,K,0))*inv(cv(rd(0,0,0,0,0,xx,K,0)))%prime
    hh = (K*K+2*K-1+3*xx*(K*K-1))*inv(K*K+2*K-1-xx*(K*K-1))%prime
    norms = []
    for delta in roots(rv*rv-4):
        rr=(rv+delta)*inv(2)%prime
        ss=rr*(xx-rr)*inv(rr*xx-1)%prime
        for pp in roots(hh):
            for u in roots(ss):
                values = []
                for zz in (1,2):
                    n=(1+rr+inv(rr)-zz*(rr+1)*(K*K-1)*inv(2*rr*K))%prime
                    L=(-rr-1+zz*((K*K-K-1)*inv(K)-pp)*inv(2))%prime
                    coords=n,u,rr*inv(u)%prime,L*inv(u)%prime,K
                    phase=(ss+rr)%prime,(1-ss*ss)*pp%prime,(1-ss*ss)*(1-pp)%prime
                    var = []
                    for idx in (0,1,10):
                        q=[0,0]
                        for (a,b,c,e),t in zip(COLUMNS,native[idx]):
                            q[c] += cv(t(*coords))*phase[0]**a*phase[1]**b*phase[2]**e
                        var.append(q)
                    values.append([((q[0]*var[2][1]-q[1]*var[2][0])*inv(zz))%prime
                                   for q in var[:2]])
                norms.append((values[0][0]*values[1][1]-values[0][1]*values[1][0])%prime)
    assert sorted(norms)==sorted([26442,26442,37868,37868,60101,60101,49614,49614])


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    linear,quadratic = sources()
    data = generic_source(linear,quadratic)
    native = source_matrix()
    q10 = physical(native[10])
    raw = []
    for row in native[:6]:
        q = physical(row)
        eq = q[0]*q10[1]-q[1]*q10[0]
        assert eq.total_degree()<=100 and len(eq)<100_000
        assert set(blocks(eq,(2,)))=={(1,),(2,)}
        raw.append(eq)
    check_identity(plane(data,raw))
    special(data,native)
    print('PASS. No equal-ratio Aa=1 candidates off qminus, including the exceptional cubic.')


if __name__=='__main__':
    main()
