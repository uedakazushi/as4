#!/usr/bin/env python3
"""Exclude the additive two-ratio branch at generic (s,r) over characteristic zero."""
import math
import resource
import signal
import time
from itertools import combinations

from flint import fmpz_mpoly_ctx, nmod_mpoly_ctx

from first_I_direct297_shift_endpoint_rows import OLD, matched_quadric, original_quadric

GLOBAL = fmpz_mpoly_ctx.get(("h","k","s","r"))
h,k,s,r = GLOBAL.gens()
BASE = fmpz_mpoly_ctx.get(("h","k","s"))
H,K,S = BASE.gens()
ZERO = BASE.constant(0)
PRIME = 65537
MOD = nmod_mpoly_ctx.get(("h","k"),PRIME)
HM,KM = MOD.gens()
PAIRS = ((0,1),(0,2),(1,3),(2,3))
EXPECTED = ((1,2,4,1,4,3,4,3,4),(2,4,4,2,1,3,4,3,4),
            (2,4,4,2,1,3,4,3,4),(6,10,4,6,1,3,4,3,8))
DEGREES = ((13,22),(19,38),(19,38),(22,45))


def shape(p):
    assert len(p)<=100000 and max(p.degrees(),default=0)<=100
    return p


def height(p):
    return max((abs(c).bit_length() for c in p.coeffs()),default=0)


def source_coefficients(form,reflected):
    data=form.to_dict()
    if reflected:
        ms=max(i for i,j,a,b,c in data)
        mr=max(j+c for i,j,a,b,c in data)
        mh=max(a-c for i,j,a,b,c in data)
        data={(ms-i,mr-j-c,mh-a+c,b,c):q for (i,j,a,b,c),q in data.items()}
    den=math.lcm(*(int(c.denominator) for c in data.values()))
    coeffs=[GLOBAL.from_dict({(a,b,i,j):int(q*den) for (i,j,a,b,c),q in data.items() if c==degree})
            for degree in range(form.degrees()[4]+1)]
    for u in (s,r,h,k,s-1,s+1,r-1,h-1,r-s,s*h-1,h-r,1-r*h,r-s*h,k-1,k+1,k-2,k-3,
              k*k+2*k-1,(2-k)**2+2*(2-k)-1):
        while all(not p%u for p in coeffs):
            coeffs=[p//u for p in coeffs]
    assert all(len(shape(p))<=100000 and height(p)<=40000 for p in coeffs)
    return coeffs


def determinant(matrix):
    w=matrix
    max_norm=max(sum(abs(c) for c in p.coeffs()) for row in w for p in row)
    assert 4*max_norm.bit_length()+5<40000
    if len(w)==3:
        out=ZERO
        for j in range(3):
            a,b=[i for i in range(3) if i!=j]
            minor=shape(shape(w[1][a]*w[2][b])-shape(w[1][b]*w[2][a]))
            out=shape(out+(-1)**j*shape(w[0][j]*minor))
        return out
    out=ZERO
    for a,b in combinations(range(4),2):
        u,v=sorted({0,1,2,3}-{a,b})
        left=shape(shape(w[0][a]*w[1][b])-shape(w[0][b]*w[1][a]))
        right=shape(shape(w[2][u]*w[3][v])-shape(w[2][v]*w[3][u]))
        out=shape(out+(-1)**(a+b+1)*shape(left*right))
    return out


def resultants(forms,rv):
    rows=[[BASE.from_dict({m[:3]:c for m,c in p.subs({"r":rv}).to_dict().items()}) for p in f]
          for f in forms]
    factors=[K,K-1,K+1,K-2,K-3,H-1,H-rv,H*rv-1,H*S-rv]
    output=[]
    for index,(left,right) in enumerate(PAIRS):
        a,b=rows[left][:],rows[right][:]
        deg=max(len(a),len(b))-1
        a+=[ZERO]*(deg+1-len(a))
        b+=[ZERO]*(deg+1-len(b))
        mat=[[ZERO]*deg for _ in range(deg)]
        assert 2*max(sum(abs(c) for c in p.coeffs()).bit_length() for p in a+b)+4<40000
        for lo,hi in combinations(range(deg+1),2):
            q=shape(shape(a[lo]*b[hi])-shape(a[hi]*b[lo]))
            for j in range(hi-lo):
                mat[hi-1-j][lo+j]=shape(mat[hi-1-j][lo+j]+q)
        if index in (1,2):
            assert all(not q%b[-1] for q in mat[-1])
            mat[-1]=[q//b[-1] for q in mat[-1]]
        degrees=[0]*len(factors)
        for axis in (0,1):
            axes=mat if axis==0 else [list(col) for col in zip(*mat)]
            for row in axes:
                for j,g in enumerate(factors):
                    while all(not q%g for q in row):
                        row[:]=[q//g for q in row]
                        degrees[j]+=1
            mat=axes if axis==0 else [list(col) for col in zip(*axes)]
        q=determinant(mat)
        for j,g in enumerate(factors):
            # Exact division by one of these binomials advances the h or k
            # exponent; bound a chain by 101 terms with coefficients <=114.
            steps=EXPECTED[index][j]-degrees[j]
            assert 0<=steps<=10
            assert height(q)+steps*101*(1+rv.bit_length())+32<40000
            for _ in range(steps):
                q,rem=divmod(q,g)
                shape(q)
                assert not rem
        assert q and q.degrees()[:2]==DEGREES[index]
        output.append(q//q.content())
    return output


def local_order(p,linear,modulus,order):
    for i in range(order):
        p,rem=divmod(p,modulus)
        assert not rem%(linear**(order-i))


def jets(polys,rv):
    for i,p in enumerate(polys):
        local_order(p,H-1,K+1,1)
        local_order(p,H-1,K-1,(1,2,2,3)[i])
        local_order(p,H-rv,K-1,(4,2,2,6)[i])
        local_order(p,H*S-rv,K*K-2*K-1,(8,10,10,10)[i])
        if i in (0,3):
            degree=p.degrees()[1]
            rev=BASE.from_dict({(h,degree-k,s):c for (h,k,s),c in p.to_dict().items()})
            local_order(rev,rv*H-1,K,1)
            local_order(rev,H*S-rv,K,2 if i==0 else 8)


def proper_sample(polys):
    fs=[MOD.from_dict({m[:2]:int(c)%PRIME for m,c in p.subs({"s":7}).to_dict().items()}) for p in polys]
    assert tuple(q.degrees() for q in fs)==DEGREES
    raw=[fs[0].resultant(p,0) for p in fs[1:]]
    div=(KM+1)*(KM-1)**10*(KM*KM-2*KM-1)**80
    assert all(not p%div for p in raw)
    assert raw[0].gcd(raw[1]).gcd(raw[2])==div
    assert raw[-1].degrees()==(0,1052)
    for root in (4081,61458):
        assert (root*root-2*root-1)%PRIME==0
        sections=[q.subs({"k":root}) for q in fs]
        assert [q.degrees()[0] for q in sections]==[13,19,19,22]
        out=sections[0]
        for q in sections[1:]:
            out=out.gcd(q)
        assert out==(HM-(11*pow(7,-1,PRIME))%PRIME)**8


def main():
    cap=2*1024**3
    resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    start=time.monotonic()
    signal.alarm(120)
    raw=[matched_quadric(1),original_quadric(0)]
    forms=[source_coefficients(f,j) for f in raw for j in (False,True)]
    assert [[max(q.degrees()[i] for q in row) for i in range(4)] for row in forms]==[
        [6,6,3,6],[6,6,3,6],[6,9,5,7],[7,9,5,8]]
    for rv in range(2,115):
        if (rv-2)%8==0:
            signal.alarm(120)
        polys=resultants(forms,rv)
        jets(polys,rv)
        if rv==11:
            proper_sample(polys)
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS: the shifted pair j=2-k has no candidate above generic (s,r) outside Aa=1")


if __name__=="__main__":
    main()
