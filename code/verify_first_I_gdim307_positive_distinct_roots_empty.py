#!/usr/bin/env python3
"""Two intrinsic positive parents of a first-form AS algebra mark the same cubic root."""
import hashlib
import itertools
import json
import resource
import signal
from functools import cache, reduce
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_gdim306_positive_moving_parent as first

B=fmpq_mpoly_ctx.get(('h','p','u'))
h,p,u=B.gens()
o=B.constant(1)
zero=B.constant(0)
QFILE=first.DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')


def substitute(polys,images):
    maxima=[max([v.degrees()[i] for v in polys if v]+[0]) for i in range(len(images))]
    return [sum((q*prod(a**e*b**(m-e) for e,m,(a,b) in zip(ex,maxima,images))
                 for ex,q in v.to_dict().items()),zero) for v in polys]


def strip(polys,units):
    content=reduce(lambda a,b:a.gcd(b),(v for v in polys if v),zero)
    if not content:
        return polys
    product=o
    for factor in units:
        while not content%factor:
            content=content/factor
            product*=factor
    return [v/product for v in polys]


def backsolve(pivots,free,zero,one):
    scale=prod(r[j] for j,r in pivots)
    vec={j:[scale*int(i==k) for i in range(len(free))] for k,j in enumerate(free)}
    for j,row in reversed(pivots):
        vec[j]=[-sum((r*vec[k][i] for k,r in enumerate(row) if k in vec),zero)/row[j] for i in range(len(free))]
    return [vec[j] for j in sorted(vec)]


def joint(cross):
    m,F=first.kernel(),first.frame()
    E,beta=first.incidence(m,F,(first.A,first.ZERO,first.C,first.ONE),first.ONE,(0,2))
    _,pivots=first.eliminate(E,beta,first.PIVOTS[0])
    # The seventh free coordinate homogenizes the normalization beta=1.

    first_frame=backsolve(pivots,[1,4,5,6,7,8,12],first.ZERO,first.ONE)[:12]
    units=[h,u,u-1,u+1]
    if cross:
        units.extend([p,h-p]); X,Y,xd,yd=h*h*p*p+h+p,h*h*p+h*p*p+1,h*p,h*p
        other=p
    else:
        X,Y,xd,yd=1-h*h*p,h-p,h,o
        other=h
    direct=[(X,xd),(Y,yd),(u,o),(h,u),(h*(h*yd-Y),u*yd)]
    reflected=[(X,xd),(Y,yd),(o,u),(u*other,o),(u*other*(other*yd-Y),yd)]
    data=strip(substitute(sum(first_frame,[]),direct),units)
    phases=[data[i:i+7] for i in range(0,len(data),7)]
    rows={}
    for j,eq in enumerate(E):
        t=strip(substitute(eq,reflected),units)
        rows[j]=strip([sum((a*b[i] for a,b in zip(t,phases)),zero) for i in range(7)],units)
    selected=[]
    free=list(range(6))
    while True:
        choices=[(sum(map(len,row)),len(row[i]),j,i) for j,row in rows.items() for i in free
                 if row[i] and strip([row[i]],units)[0].is_constant()]
        if not choices:
            break
        _,_,j,i=min(choices)
        row=rows.pop(j); free.remove(i); selected.append((i,row))
        for l,target in rows.items():
            if target[i]:
                rows[l]=strip([row[i]*a-target[i]*b for a,b in zip(target,row)],units)
    assert not any(any(row) for row in rows.values())
    assert free==([2,3] if cross else [2,4,5])
    free.append(6)
    span=backsolve(selected,free,zero,o)
    # Remove only invertible common factors of the entire matrix.
    width=len(free)
    data=strip([sum((a*b[j] for a,b in zip(row,span)),zero) for row in phases for j in range(width)],units)
    return [data[i:i+width] for i in range(0,len(data),width)],units,[(X,xd),(Y,yd),(u*u+1,u)]


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    joint(False)
    frame,units,params=joint(True)
    S=fmpq_mpoly_ctx.get(('h','p','u','a','b','d'))
    H,P,U,a,b,d=S.gens()
    Z=S.constant(0)
    lift=lambda g:S.from_dict({i+(0,0,0):c for i,c in g.to_dict().items()})
    phase=[sum((lift(q)*z for q,z in zip(row,(a,b,d))),Z) for row in frame]
    unitS=list(map(lift,units))
    def unit_only(z,factors):
        assert z
        for q in factors:
            while not z%q:
                z=z/q
        assert z.is_constant(),z
    def proportional(actual,expected,factors):
        value,remain=divmod(actual,expected)
        assert not remain
        unit_only(value,factors)
    ring=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    assert hashlib.sha256(QFILE.read_bytes()).hexdigest()=='5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    q=fmpq_mpoly(json.loads(QFILE.read_text())['known_six_quadrics'][1],ring)
    deg=q.degrees()[12:]
    Q=sum((lift(c*prod(n**e*den**(t-e) for (n,den),e,t in zip(params,m[12:],deg)))
           *prod(z**e for z,e in zip(phase,m[:12]) if e) for m,c in q.to_dict().items()),Z)
    entries=json.loads(first.DATA.read_text())['global_kernel_numerator']
    coeffs=substitute([fmpq_mpoly(v,first.ORIGINAL) for row in entries for v in row],params)
    mat={pair:sum((lift(g)*v for g,v in zip(coeffs[i*12:(i+1)*12],phase)),Z) for i,pair in enumerate(first.TWELVE)}
    @cache
    def pf(indices):
        if not indices:
            return S.constant(1)
        return sum(((-1)**(j+1)*mat[indices[0],indices[j]]*pf(indices[1:j]+indices[j+1:]) for j in range(1,len(indices))),Z)
    first_six=tuple(range(6)); main=pf(first_six)
    K=(U*U+1)*a-2*U*b
    L=(2*H**2*P**2+H+P)*d+2*(U*U-1)*(H*P**2+1)*a
    F=2*(U*U-1)*(H*P**2+1)*a+(H-P)*d
    G=(-2*H**2*P**2+H+P)*d-4*H*P**2*U*b+(4*H*P**2+2*U*U-2)*a
    collision=H-P*U*U
    proportional(main,collision**3*K**2*L,unitS)
    proportional(Q,collision*K*G,unitS)
    proportional(pf(first_six+(9,10)),collision**3*K**2*a*F,unitS)
    proportional(pf(first_six+(9,11)),collision**3*K**2*(H*d+2*U**2*a)*F,unitS)
    residual=pf(first_six+(6,7))/(collision**3*K**2)
    def component(f,j):
        return B.from_dict({m[:3]:c for m,c in f.to_dict().items() if m[j+3]})
    fa,fb=component(F,0),component(F,2)
    ga,gb,gc=(component(G,i) for i in range(3))
    vec=(-fb*gb,ga*fb-gc*fa,fa*gb)
    def evaluate(f):
        return sum((B.from_dict({m[:3]:c})*prod(z**i for z,i in zip(vec,m[3:])) for m,c in f.to_dict().items()),zero)
    assert evaluate(F)==evaluate(G)==0
    proportional(evaluate(residual),evaluate(K)*evaluate(L),units)
    signal.alarm(0)
    print('PASS same-root projective three-space and distinct-root projective plane before quadrics; all distinct roots excluded by one original quadric and three original Pfaffians')


if __name__=='__main__':
    verify()
