#!/usr/bin/env python3
"""Eliminate the prescribed slope and both axes on the negative marked-parent chart."""
import gzip
import hashlib
import json
import resource
import signal
from functools import reduce
from pathlib import Path

from flint import fmpq_mpoly,fmpq_mpoly_ctx
import first_I_gdim310_mixed_incidence as native
from first_I_gdim315_negative_joint import negative_chart
from first_I_gdim316_negative_reduction import A,C,gate,h,j,monic,one,p,params,s0,substitute,u,zero
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric

K=fmpq_mpoly_ctx.get(('s','j','Y','X','Z'))
s,J,Y,X,Z=K.gens();ONE=K.constant(1);ZERO=K.constant(0)
CERT=Path(__file__).resolve().parents[1]/'certificates/first_I_gdim317_negative_resonance_cubic.json.gz'


def descend(f):
    # X=h³, Y=h²p, Z=huC. The physical common h,u powers can be units.
    terms=[(m[0]-2*m[1]-m[4],m[1],m[2]-m[4],m[4],m[5],q)
           for m,q in f.to_dict().items()]
    if not terms:
        return ZERO
    mh=min(m[0]for m in terms);mu=min(m[2]for m in terms)
    assert all((e-mh)%3==(v-mu)%2==0 for e,k,v,a,b,q in terms)
    d={((v-mu)//2,b,k,(e-mh)//3,a):q for e,k,v,a,b,q in terms}
    assert len(d)==len(terms)
    return K.from_dict(d)


def chart(axis,indices):
    position=zero if axis else h*u**3
    images=[(h,one),(p,one),(u,one),(position,one),(C,one),(j,one)]
    S,lift,phase,row,beta=negative_chart(images,native.BASE+(gate,j,j-1,j+1))
    d=S.gens()[-1]
    assert len(S.gens())==7
    fs=[row[i]/d for i in ((0,1) if axis else (6,1))]
    fs += [original_quadric(i,phase,lift,params)/d**2 for i in indices]
    return [descend(f) for f in fs]


def rs_nonconstant():
    # Here division by j−3 is allowed. The final primitive j-resultants are in Q[s].
    unit=(s,J,J-1,J+1,J-3,s-1,X)
    forms=[monic(f,unit) for f in chart(False,list(range(8))+[10])]
    mapping=[(s,ONE),(J,ONE),(Y,ONE),(-Y*(s*s*(J+1)-s*J)-(s-1)*(2*J+1)-1,s**3),
             (s*s*Y+s-1,ONE)]
    assert monic(forms[0]-forms[-1],unit)==monic((J-3)*(Z-s*s*Y-s+1),unit)
    assert substitute(forms[0],mapping,ZERO)==substitute(forms[-1],mapping,ZERO)==0
    assert monic(substitute(X*s*s+Y*s+1,mapping,ZERO),unit)==monic(s*Y+2,unit)
    f=[monic(substitute(q,mapping,ZERO),unit+(s*Y+2,)) for q in forms]
    assert f[1]==monic((J+1)*s*Y+2*s+2*J,unit)
    mapping[2]=(-2*(s+J),s*(J+1));mapping[3]=(X,ONE);mapping[4]=(Z,ONE)
    f=[monic(substitute(q,mapping,ZERO),unit) for q in f]
    out=reduce(lambda a,b:a.gcd(b),(f[3].resultant(f[i],1) for i in (4,5,6,7,8,9)))
    assert out==s**2*(s-1)**4


def rs_three():
    # Keep the generic j pivot choices when specializing j to three.
    forms=[monic(f,(s,J,J-1,J+1,s-1,X))for f in chart(False,list(range(6)))]
    mapping=[(s,ONE),(3*ONE,ONE),(Y,ONE),(3*Y*s*(s+1)-7*Z-1,s**3),(Z,ONE)]
    W=4*s*s*Y+3*s*Y+s-7*Z-1
    assert substitute(forms[0],mapping,ZERO)==0
    assert monic(substitute(X*s*s+Y*s+1,mapping,ZERO),(s,))==monic(W)
    f=[monic(substitute(q,mapping,ZERO),(s,s-1,W)) for q in forms[1:]]
    data=CERT.read_bytes()
    assert hashlib.sha256(data).hexdigest()=='51a534830047ebc0bf1dd11291fa91ec072dd90f955b3896120a893bbdbbb237'
    assert sum((f[i]*fmpq_mpoly(weight,K) for i,weight in json.loads(gzip.decompress(data))),ZERO)==W**3


def axis_three():
    unit=(s,X,Z+1,s-1)
    forms=[monic(f.subs({'j':3}),unit) for f in chart(True,list(range(6)))]
    mapping=[(s,ONE),(J,ONE),((4*(Z+1)**2-3-3*s*s*X),3*s),(X,ONE),(Z,ONE)]
    f=[monic(substitute(q,mapping,ZERO),unit) for q in forms]
    assert not f[0]
    Q=f[1]
    assert Q==monic(9*s*s*X-24*s*Z-12*s-12*Z**2+13*Z+4)
    mapping[2]=(Y,ONE);mapping[3]=(-Q.subs({'X':0}),Q.derivative(3))
    f=[monic(substitute(q,mapping,ZERO),unit) for q in f[2:]]
    out=reduce(lambda a,b:a.gcd(b),(f[3].resultant(f[i],4) for i in (0,1,2,4,5)))
    assert out==s*(s-1)**2


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    rs_nonconstant();rs_three();axis_three()
    signal.alarm(0)
    print('PASS negative-first: all r=s and both projective axes excluded using two exact univariate gcds and a six-row cubic identity')


if __name__=='__main__':
    verify()
