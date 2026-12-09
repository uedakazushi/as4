#!/usr/bin/env python3
"""Every positive-positive first-form phase satisfies all three constructing linears."""
import itertools
import json
import resource
import signal
from functools import cache
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_gdim306_positive_moving_parent as first
import verify_first_I_gdim307_positive_distinct_roots_empty as joint

S=fmpq_mpoly_ctx.get(('h','p','u','a','b','c','d'))
h,p,u,a,b,c,d=S.gens()
B=joint.B
Z=S.constant(0)
ONE=S.constant(1)
BASE=(h,u,u-1,u+1)


def lift(g):
    return S.from_dict({m+(0,0,0,0):q for m,q in g.to_dict().items()})


def strip(value,units=BASE):
    if not value:
        return value
    for q in units:
        while not value%q:
            value=value/q
    return value/value.leading_coefficient()


def phase_coeffs(f,monomials):
    groups={m:{} for m in monomials}
    for m,q in f.to_dict().items():
        groups[m[3:]][m[:3]]=q
    return [B.from_dict(v) for v in groups.values()]


def unit_pivot(rows,target):
    units=(joint.h,joint.u,joint.u-1,joint.u+1)
    coefficients=rows.copy()
    for index,column in ((0,2),(1,4),(2,8)):
        row=coefficients.pop(index)
        pv=row[column]
        assert pv and joint.strip([pv],units)[0].is_constant()
        for j,v in coefficients.items():
            if v[column]:
                coefficients[j]=joint.strip([pv*c-v[column]*q for c,q in zip(v,row)],units)
        if target[column]:
            target=joint.strip([pv*c-target[column]*q for c,q in zip(target,row)],units)
    assert not any(target)


def data():
    frame,_,params=joint.joint(False)
    phases=[sum((lift(g)*z for g,z in zip(row,(a,b,c,d))),Z) for row in frame]
    raw=json.loads(first.DATA.read_text())
    def evalrows(rows):
        coeff=joint.substitute([fmpq_mpoly(v,first.ORIGINAL) for r in rows for v in r],params)
        return [sum((lift(w)*z for w,z in zip(coeff[i:i+12],phases)),Z) for i in range(0,len(coeff),12)]
    lin=evalrows(raw['linear_rows'])
    L=strip(lin[0]); assert strip(lin[2])==L and not lin[1]%L
    assert strip(L.derivative(4))==ONE
    mat=dict(zip(first.TWELVE,evalrows(raw['global_kernel_numerator'])))
    @cache
    def pf(idx):
        if not idx:
            return ONE
        return sum(((-1)**(j+1)*mat[idx[0],idx[j]]*pf(idx[1:j]+idx[j+1:]) for j in range(1,len(idx))),Z)
    K=h**4*d+h**3*p*d+2*h**3*u**2*a-2*h**2*p*a-4*h**2*u*c+h*d-2*a
    assert not pf(tuple(range(6)))%K
    qin=json.loads(joint.QFILE.read_text())['known_six_quadrics'][1]
    ring=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    pol=fmpq_mpoly(qin,ring); degrees=pol.degrees()[12:]
    Q=strip(sum((lift(q*prod(n**e*de**(g-e) for (n,de),e,g in zip(params,ex[12:],degrees)))
                 *prod(z**e for z,e in zip(phases,ex[:12]) if e) for ex,q in pol.to_dict().items()),Z))
    # F is the original word frame times 2hu. Its last six columns have i suppressed.
    F=[]
    for row in first.frame():
        F.append([sum((v*h**(1-m[0])*(1-h*h*p)**m[0]*(h-p)**m[1]*u**m[2] for m,v in cf.to_dict().items()),Z) for cf in row])
    vectors=((0,u,-1,0),(h,0,h*p,u),(0,1,-u,0),(u*h,0,u*h*p,1))
    @cache
    def word(pair):
        v,w=(vectors[i] for i in pair)
        return [sum((vv*ww*F[4*i+j][k] for i,vv in enumerate(v) for j,ww in enumerate(w) if vv and ww),Z) for k in range(12)]
    @cache
    def gram(word1,word2):
        v,w=word(word1),word(word2)
        re,im=Z,Z
        for (i,j),coeff in mat.items():
            diff=coeff*(v[i]*w[j]-v[j]*w[i])
            if i<6<=j:
                im+=diff
            else:
                re+=diff*(1 if j<6 else -1)
        return re,im
    @cache
    def word_pf(words):
        if not words:
            return ONE,Z
        re,im=Z,Z
        for j in range(1,len(words)):
            x,y=gram(words[0],words[j]); z,t=word_pf(words[1:j]+words[j+1:]); sign=(-1)**(j+1)
            re+=sign*(x*z-y*t); im+=sign*(x*t+y*z)
        return re,im
    aligned=((0,2),(0,3),(2,0),(2,1))
    B2=h*d+2*(u*u-1)*a
    for pos,xx in (((0,1),d),((2,3),B2)):
        re,im=gram(*(aligned[j] for j in pos))
        assert (strip(re),strip(im))==(strip(xx),strip(xx))
    def residual(words):
        re,_=word_pf(aligned+words)
        return strip(re/(d*B2))
    Q1=residual(((1,1),(1,2),(2,3),(3,0)))
    Q2=residual(((0,1),(1,2),(2,3),(3,0)))
    mons=sorted({tuple(int(k==i)+int(k==j) for k in range(4)) for i,j in itertools.combinations_with_replacement(range(4),2)})
    unit_pivot({i:phase_coeffs(v,mons) for i,v in enumerate((Q,Q1,Q2))},phase_coeffs(K*L,mons))
    return L,K,pf,(Q,Q1,Q2)


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    data();signal.alarm(0)
    print('PASS all three original constructing linears on positive-positive same-root phases, all first-form coefficients, no nonstructural pivot')


if __name__=='__main__':
    verify()
