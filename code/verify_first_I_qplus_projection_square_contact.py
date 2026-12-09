#!/usr/bin/env python3
"""Four general-parent contact bounds at the generic divisor r^2=s."""
import argparse
import gzip
import hashlib
import json
import resource
import signal
from collections import defaultdict
from functools import lru_cache
from math import comb
from pathlib import Path

from flint import fmpz_mpoly_ctx

ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'certificates/first_I_ex271_parent_minors.json.gz'
HASH='0f33d218e29517f68c92f6118eb789c095e4d7ae1b48127445c5e4f47f33c687'
WEIGHTS=((1,1,1,4),(1,1,2,6),(2,3,4,14),(2,3,2,8))


def check_component(rows,column):
    ctx=fmpz_mpoly_ctx.get(('h','x'))
    h,x=ctx.gens()
    z=1+x
    groups=defaultdict(dict)
    for n,s,r,ell,a,b in rows:
        groups[n,r,ell][2*s,0]=(a,b)[column]
    base={key:ctx.from_dict(dd) for key,dd in groups.items()}
    del groups
    bmax=max(b for b,c,d in base)
    dmax=max(d for b,c,d in base)
    targets=[(i,j,max((v-b*i-c*j+a-1)//a for a,b,c,v in WEIGHTS))
             for i in range(8) for j in range(8) if any(b*i+c*j<v for a,b,c,v in WEIGHTS)]
    assert len(targets)==13 and max(i for i,j,e in targets)==5
    N=h*z+h*h+z*z
    D=(1-z*z)*(z-h)

    for i,j,e in targets:
        modulus=x**e
        @lru_cache(None)
        def core(n,ell,w):
            return ((h+1)**(5-w)*(N**n%modulus)*(D**ell%modulus))%modulus

        result=ctx.constant(0)
        for (b,c,d),g in base.items():
            if j>d or b+d-j<i:
                continue
            angle=ctx.constant(0)
            for u in range(max(0,i+j-d),min(i,b)+1):
                p=d-j-i+u
                if p>=e:
                    continue
                k=i-u
                scalar=comb(b,u)*comb(d,j)*comb(d-j,k)*(-1)**k
                angle+=scalar*h**(c+bmax-b+i)*core(b-u,p,k)
            multiplier=(angle*(z**(c+bmax+dmax-b-d+i+j)%modulus))%modulus
            result+=g*multiplier
        assert not result
        core.cache_clear()


def verify(path):
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    with gzip.open(path,'rt') as source:
        packet=json.load(source)
    assert hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest()==HASH
    assert [len(row) for row in packet]==[3713,3714,11946]
    for row in packet:
        for component in (0,1):
            check_component(row,component)
    signal.alarm(0)
    print('PASS r^2=s: all 13 exact jets for all three forms and both K components; outer order >=162')


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('source',nargs='?',type=Path,default=FILE)
    verify(args.parse_args().source)
