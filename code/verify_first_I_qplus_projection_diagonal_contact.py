#!/usr/bin/env python3
"""The generic r=s valuation of the nested parent resultant."""
import argparse
import gzip
import hashlib
import json
import resource
import signal
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

from flint import fmpz_poly
from verify_first_I_qplus_projection_square_contact import FILE,HASH

LAMBDAS=(Fraction(-1),Fraction(0),Fraction(2,3),Fraction(1))


def profile(rows,component):
    h=fmpz_poly([0,1])
    numerator=1+h+h*h
    nmax=max(m[0] for m in rows)
    groups=defaultdict(dict)
    @lru_cache(None)
    def power(a,b):
        return h**a*numerator**b
    # First take the y coefficients after multiplying by the unit h^nmax.
    for n,s,r,d,a,b in rows:
        val=(a,b)[component]
        if not val:
            continue
        for j in range(n+1):
            coeffs=groups[j,d]
            coeffs[r]=coeffs.get(r,0)+val*comb(n,j)*power(s+nmax-n+j,n-j)
    power.cache_clear()
    # Then find the first x coefficient of each surviving polynomial in r=h+x.
    out={}
    for key,coeffs in groups.items():
        for e in range(max(coeffs)+1):
            val=sum((g*comb(r,e)*h**(r-e) for r,g in coeffs.items() if r>=e),fmpz_poly([]))
            if val:
                out[key]=e
                break
    return out


def hull(points):
    result=[]
    for i,w in points:
        while len(result)>=2:
            j,v=result[-1]
            k,u=result[-2]
            if (w-v)*(j-k)>(v-u)*(i-j):
                break
            result.pop()
        result.append((i,w))
    return result


def min_resultant(first,second):
    a=hull(first)
    value=second[-1][0]*a[-1][1]
    for (i,v),(j,w) in zip(a,a[1:]):
        mu=Fraction(v-w,j-i)
        value+=(j-i)*min(b+t*mu for t,b in second)
    return value


def check(path):
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    with gzip.open(path,'rt') as source:
        packet=json.load(source)
    assert hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest()==HASH
    assert [max(m[0]+m[3] for m in row) for row in packet]==[8,8,12]
    tables=[]
    for rows in packet:
        left,right=(profile(rows,column) for column in (0,1))
        val={key:min(v[key] for v in (left,right) if key in v) for key in left.keys()|right.keys()}
        tables.append({lam:[(d,min(e+i*lam for (i,k),e in val.items() if k==d))
                            for d in sorted({k for i,k in val})] for lam in LAMBDAS})
    T=[]
    for lam in LAMBDAS:
        A=[tab[lam] for tab in tables]
        assert [row[-1][0] for row in A]==[8,8,11]
        divisor=4*min(lam,1)+4*min(lam,0)+4
        T.append([min_resultant(A[0],B)-divisor for B in A[1:]])
    assert T==[[-54,-80],[0,0],[10,10],[12,12]]
    outer=[[(j,max(row[i]-lam*j for lam,row in zip(LAMBDAS,T))) for j in range(deg+1)]
           for i,deg in enumerate((56,88))]
    assert min_resultant(*outer)==178
    signal.alarm(0)
    print('PASS r=s in K(s): nested resultant order >=178 at formal degrees 56 and 88')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',nargs='?',type=Path,default=FILE)
    check(parser.parse_args().source)
